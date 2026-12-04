# Topsicle fast core
#
# Drop-in replacement for the hot paths in allsteps.py (patternTRC_count, bound_detect,
# rawCountPattern). It produces the same numbers as v1.1.0 but:
#   1. reads the input ONCE (v1.1.0 re-read the subset file once per telomere read)
#   2. counts k-mers per window with a prefix sum, O(read length), instead of running
#      every regex on every overlapping window
#   3. finds the single change point in closed form (same answer as
#      ruptures.Binseg(model="l2").predict(n_bkps=1), without the Python loop)
#   4. hands telomere reads to a worker pool, so --threads helps for a single file
#
# Quirks of v1.1.0 that are kept on purpose so results stay identical:
#   - a "window" is windowSize-1 bases long (s[start:start+windowSize-1])
#   - a k-mer with zero hits in a window is counted as 1
#   - k-mer hits are counted without overlap (as re.finditer / str.count do)
#   - the change point is only searched at every 5th window (ruptures default jump=5)

import gzip
import io
import math
import os
import shutil
import subprocess

import numpy as np

_COMPLEMENT = str.maketrans("ACGT", "TGCA")


# --------------------------------------------------------------------------------------
# k-mers
# --------------------------------------------------------------------------------------
def telomere_kmers(pattern, k):
    """All distinct k-mers of the (circular) telomere repeat, and their complements.

    Same output as allsteps.patterns_to_search.
    """
    doubled = (pattern + pattern).upper()
    origin = sorted({doubled[i:i + k] for i in range(len(doubled) - k + 1)})
    comp = [kmer.translate(_COMPLEMENT) for kmer in origin]
    return origin, comp


def c_rich_pattern(pattern):
    """Return (pattern to use, status) so that the C-rich strand is searched.

    Topsicle looks for the C-rich telomere strand at the start of a read (and its
    complement at the end), so --pattern has to be the C-rich strand written 5' to 3'
    (CCCTAA for human, CCCTAAA for Arabidopsis; any rotation is fine).
    status: 'ok', 'converted' (G-rich input was reverse-complemented) or
    'undetermined' (as many G as C, so the strand cannot be told).
    """
    p = pattern.upper()
    g, c = p.count("G"), p.count("C")
    if g > c:
        return p.translate(_COMPLEMENT)[::-1], "converted"
    if g == c:
        return p, "undetermined"
    return p, "ok"


def _self_overlapping(kmer):
    """True if two copies of the k-mer can overlap (e.g. AAA, ACAC)."""
    return any(kmer[:i] == kmer[-i:] for i in range(1, len(kmer)))


# --------------------------------------------------------------------------------------
# reading
# --------------------------------------------------------------------------------------
def _open_binary(path, threads=1):
    """Open a (possibly gzipped) file for reading bytes, as fast as this machine allows.

    Returns (handle, process_or_None).
    Order of preference for .gz (fastest first, as measured):
    rapidgzip (multi-threaded) > python-isal > pigz subprocess > Python's gzip module.
    """
    if not path.endswith(".gz"):
        return open(path, "rb", buffering=1 << 20), None
    try:
        import rapidgzip
        return rapidgzip.open(path, parallelization=max(1, threads)), None
    except ImportError:
        pass
    try:
        from isal import igzip
        return igzip.open(path, "rb"), None
    except ImportError:
        pass
    pigz = shutil.which("pigz")
    if pigz:
        proc = subprocess.Popen([pigz, "-dc", path], stdout=subprocess.PIPE, bufsize=1 << 20)
        return proc.stdout, proc
    return gzip.open(path, "rb"), None


def sniff_format(path):
    """Return 'fastq', 'fasta' or None, plus whether a FASTQ is plain 4-line."""
    opener = gzip.open if path.endswith(".gz") else open
    try:
        with opener(path, "rt", encoding="utf-8") as handle:
            lines = [handle.readline() for _ in range(5)]
    except (UnicodeDecodeError, OSError, EOFError):  # binary or unreadable file: not reads
        return None, False
    if lines[0].startswith("@"):
        four_line = (lines[2].startswith("+")
                     and len(lines[1]) == len(lines[3])
                     and (lines[4] == "" or lines[4].startswith("@")))
        return "fastq", four_line
    if lines[0].startswith(">"):
        return "fasta", False
    return None, False


def read_records(path, threads=1):
    """Yield (title, sequence, quality_or_None) for every record, in file order.

    title is the full header line without '@' / '>'.
    """
    fmt, four_line = sniff_format(path)
    if fmt is None:
        raise ValueError(f"Cannot tell whether {path} is FASTA or FASTQ. Check the input.")
    binary, proc = _open_binary(path, threads)
    handle = io.TextIOWrapper(binary, encoding="utf-8", newline="\n")
    try:
        if fmt == "fastq" and four_line:
            readline = handle.readline
            while True:
                title = readline()
                if not title:
                    break
                seq = readline()
                plus = readline()
                qual = readline()
                if title[0] != "@" or plus[:1] != "+":
                    raise ValueError(f"Malformed FASTQ record near '{title.strip()[:80]}' in {path}")
                yield title[1:].rstrip("\r\n"), seq.rstrip("\r\n"), qual.rstrip("\r\n")
        elif fmt == "fastq":  # line-wrapped FASTQ: use Biopython's tolerant parser
            from Bio.SeqIO.QualityIO import FastqGeneralIterator
            for record in FastqGeneralIterator(handle):
                yield record
        else:
            from Bio.SeqIO.FastaIO import SimpleFastaParser
            for title, seq in SimpleFastaParser(handle):
                yield title, seq, None
    finally:
        handle.close()
        if proc is not None:
            proc.wait()


def write_record(out, title, seq, qual):
    """Write one record the way Bio.SeqIO.write does (FASTQ on 4 lines, FASTA wrapped at 60)."""
    if qual is not None:
        out.write(f"@{title}\n{seq}\n+\n{qual}\n")
    else:
        out.write(f">{title}\n")
        for i in range(0, len(seq), 60):
            out.write(seq[i:i + 60] + "\n")


# --------------------------------------------------------------------------------------
# step 1: does the read start / end with telomere?  (TRC statistic)
# --------------------------------------------------------------------------------------
def trc_call(seq, origin, comp, ratio_perfect_hit, cutoff, no_bp=1000):
    """Return (kmer, 'forward'|'reverse', TRC) if the read passes the cutoff, else None.

    Same decision rule as allsteps.patternTRC_count.
    """
    head = seq[:no_bp].upper()
    best_start = 0
    best_start_kmer = origin[0]
    for kmer in origin:
        c = head.count(kmer)
        if c > best_start:
            best_start, best_start_kmer = c, kmer

    tail = seq[-no_bp:][::-1].upper()
    best_end = 0
    best_end_kmer = origin[0]
    for kmer in comp:
        c = tail.count(kmer)
        if c > best_end:
            best_end, best_end_kmer = c, kmer

    trc_start = best_start / ratio_perfect_hit
    trc_end = best_end / ratio_perfect_hit
    if trc_start > trc_end:
        if trc_start > cutoff:
            return best_start_kmer, "forward", trc_start
    elif trc_end > cutoff:
        return best_end_kmer, "reverse", trc_end
    return None


# --------------------------------------------------------------------------------------
# step 2: where does the telomere stop?
# --------------------------------------------------------------------------------------
def window_counts(s, kmers, window_size, slide, legacy=False):
    """Per-window, per-k-mer hit counts.

    s: upper-case sequence, already trimmed.
    legacy: count exactly as v1.1.0 did (see the notes at the top of this file).
    Returns (starts, counts) where counts has shape (len(kmers), len(starts)).
    """
    n = len(s)
    starts = np.arange(0, n - window_size + 1, slide, dtype=np.int64)
    counts = np.zeros((len(kmers), starts.size), dtype=np.int64)
    if starts.size == 0:
        return starts, counts
    # v1.1.0 windows were one base shorter than windowSize
    wlen = window_size - 1 if legacy else window_size
    arr = np.frombuffer(s.encode("ascii", "replace"), dtype=np.uint8)

    for row, kmer in enumerate(kmers):
        k = len(kmer)
        if k > wlen or k > n:
            continue
        if _self_overlapping(kmer):
            # rare (short k-mers such as AAA): fall back to exact non-overlapping counts
            counts[row] = [s.count(kmer, i, i + wlen) for i in starts.tolist()]
            continue
        codes = kmer.encode("ascii")
        hit = arr[0:n - k + 1] == codes[0]
        for j in range(1, k):
            hit &= arr[j:n - k + 1 + j] == codes[j]
        csum = np.zeros(hit.size + 1, dtype=np.int64)
        np.cumsum(hit, out=csum[1:])
        counts[row] = csum[starts + (wlen - k + 1)] - csum[starts]

    if legacy:  # v1.1.0 recorded a k-mer with no hit in a window as one hit
        counts[counts == 0] = 1
    return starts, counts


def single_changepoint(y, jump=5, min_size=2):
    """Index of the best single mean-shift change point of y (least squares).

    Gives the same index as ruptures.Binseg(model="l2", jump=5, min_size=2)
    .fit(y).predict(n_bkps=1)[0], including its tie-breaking. Returns None when the
    signal is too short to be split.
    """
    y = np.ascontiguousarray(y, dtype=np.float64)
    n = y.size
    if n // jump < 1 or math.ceil(min_size / jump) * jump + min_size > n:
        return None
    cand = np.arange(0, n, jump)
    cand = cand[(cand >= min_size) & (n - cand >= min_size)]
    if cand.size == 0:
        return None

    csum = np.concatenate(([0.0], np.cumsum(y)))
    left = csum[cand]
    right = csum[n] - left
    score = left * left / cand + right * right / (n - cand)  # = gain + constant
    best = score.max()
    near = cand[score >= best - 1e-9 * max(1.0, abs(best))]
    if near.size == 1:
        return int(near[0])

    # (near-)ties: redo those few candidates with ruptures' own arithmetic and tie-break
    sig = y.reshape(-1, 1)
    total = sig.var(axis=0).sum() * n
    gains = []
    for b in near.tolist():
        gain = total - sig[:b].var(axis=0).sum() * b - sig[b:].var(axis=0).sum() * (n - b)
        gains.append((gain, b))
    return max(gains)[1]


# Read flags (not used with --legacy). A flagged read keeps its row in the output, but its
# length is left out of the median because the reported boundary cannot be trusted.
FLAG_OK = "ok"
FLAG_NO_BOUNDARY = "no_boundary"      # no clear drop in repeat density at the reported boundary
FLAG_INTERNAL_GAP = "internal_gap"    # long repeat-free stretch inside the reported telomere
FLAG_NOTES = {
    FLAG_NO_BOUNDARY: "no clear drop in repeat density at the boundary",
    FLAG_INTERNAL_GAP: "long stretch with almost no repeats inside the telomere",
}
NO_BOUNDARY_RATIO = 0.5   # flag when density after the boundary is more than this share of density before it
GAP_DENSITY = 0.10        # a window is "almost repeat-free" below this share of the telomere-side density
GAP_MIN_BP = 500          # flag when almost repeat-free windows cover at least this many bases in a row


def read_flag(y, cp, slide, window_size):
    """Reason code for a read, from its repeat-density profile y and boundary index cp."""
    if cp is None or cp <= 0 or cp >= len(y):
        return FLAG_NO_BOUNDARY
    before = float(np.mean(y[:cp]))
    after = float(np.mean(y[cp:]))
    if before <= 0 or after > NO_BOUNDARY_RATIO * before:
        return FLAG_NO_BOUNDARY
    low = np.asarray(y[:cp]) < GAP_DENSITY * before
    longest = run = 0
    for is_low in low.tolist():
        run = run + 1 if is_low else 0
        if run > longest:
            longest = run
    if longest and (longest - 1) * slide + window_size >= GAP_MIN_BP:
        return FLAG_INTERNAL_GAP
    return FLAG_OK


def telomere_profile(seq, tail, origin, comp, window_size, slide, trimfirst, maxlengthtelo,
                     legacy=False):
    """Window positions (bp from the telomere end of the read) and per-k-mer counts."""
    maxlen = min(maxlengthtelo, len(seq))
    if tail == "forward":
        s = seq[trimfirst:maxlen].upper()
        kmers = origin
    else:
        s = seq[::-1][trimfirst:maxlen].upper()
        kmers = comp
    starts, counts = window_counts(s, kmers, window_size, slide, legacy=legacy)
    return starts, counts, kmers, maxlen


def telomere_length(seq, tail, origin, comp, window_size, slide, trimfirst, maxlengthtelo,
                    return_profile=False, legacy=False):
    """Telomere length (bp) of one telomere read; 0 when no boundary can be placed.

    With legacy=True the result is the same as allsteps.bound_detect (v1.1.0) for a read
    whose telomere end ('tail') is known.
    """
    starts, counts, kmers, maxlen = telomere_profile(
        seq, tail, origin, comp, window_size, slide, trimfirst, maxlengthtelo, legacy=legacy)
    # v1.1.0 reported the start of the window at the drop, which is about half a window
    # short of the true boundary; the window centre is reported now
    x = starts + trimfirst + (0 if legacy else window_size // 2)
    y = counts.sum(axis=0) / len(kmers)
    # v1.1.0 only tested every 5th window as a possible boundary (ruptures default)
    cp = single_changepoint(y, jump=5 if legacy else 1) if starts.size else None
    boundary = 0
    if cp is not None:
        point = int(x[cp])
        if point <= maxlen and point != 0:
            boundary = point
    if return_profile:
        flag = "" if legacy else read_flag(y, cp, slide, window_size)
        return boundary, x, y, starts, counts, kmers, maxlen, cp, flag
    return boundary


# --------------------------------------------------------------------------------------
# worker side (one telomere read per task)
# --------------------------------------------------------------------------------------
_PARAMS = {}


def init_worker(params):
    _PARAMS.clear()
    _PARAMS.update(params)
    if params.get("plot"):
        import matplotlib
        matplotlib.use("Agg")


def process_read(task):
    """task = (index, read_id, sequence, tail). Returns (index, telomere_length, flag).

    flag is a reason code (see FLAG_NOTES), or an empty string with --legacy.
    """
    idx, read_id, seq, tail = task
    p = _PARAMS
    boundary, x, y, starts, counts, kmers, maxlen, cp, flag = telomere_length(
        seq, tail, p["origin"], p["comp"], p["window_size"], p["slide"],
        p["trimfirst"], p["maxlengthtelo"], return_profile=True, legacy=p.get("legacy", False))

    image_num = idx + 1
    if p.get("plot") and cp is not None:
        import matplotlib.pyplot as plt
        point = int(x[cp])
        plt.figure(figsize=(7.5, 3), dpi=300)
        plt.plot(x, y, color="#000000", linestyle="-", linewidth=2)
        plt.axvline(x=point, color="#FF2C2C", linewidth=2, linestyle="--",
                    label=f"x = boundary point: {point}")
        plt.title(f"mean window + boundary point of {read_id}")
        plt.xlabel("base pair (bp)")
        plt.ylabel("mean window value")
        plt.xlim(0, p["rangecp"] if p.get("rangecp") else maxlen)
        plt.tight_layout()
        plt.grid(True)
        plt.savefig(f"{p['output_dir']}/plot_{p['kmer_len']}_{image_num}.png", format="png", dpi=300)
        plt.close()

    if p.get("rawcount"):
        import pandas as pd
        n_k, n_w = counts.shape
        table = pd.DataFrame({
            "tail": tail,
            "position": np.repeat(starts, n_k),
            "pattern": np.tile(np.array(kmers, dtype=object), n_w),
            "count": counts.T.reshape(-1),
        })
        table.to_csv(f"{p['output_dir']}/rawcount_{p['kmer_len']}_{image_num}.csv")

    return idx, boundary, flag


# --------------------------------------------------------------------------------------
# reader side (main process): one pass over the file
# --------------------------------------------------------------------------------------
def scan_file(path, pattern, kmer_len, cutoff, min_seq_length, subset_handle=None,
              only_read=None, threads=1, stats=None, no_bp=1000):
    """Single pass over the input. Yields a task for every read that passes the TRC cutoff.

    Each passing read is also written to subset_handle (the *_trc_over_X file).
    stats (dict) receives 'reads', 'long_enough', 'telomere' counters and the per-read
    'ids' and 'trc' lists, in the order tasks are yielded.
    """
    origin, comp = telomere_kmers(pattern, kmer_len)
    ratio = no_bp / len(pattern)
    if stats is None:
        stats = {}
    stats.update(reads=0, long_enough=0, telomere=0, ids=[], trc=[])
    idx = 0
    for title, seq, qual in read_records(path, threads):
        stats["reads"] += 1
        if len(seq) <= min_seq_length:
            continue
        stats["long_enough"] += 1
        call = trc_call(seq, origin, comp, ratio, cutoff, no_bp)
        if call is None:
            continue
        stats["telomere"] += 1
        if subset_handle is not None:
            write_record(subset_handle, title, seq, qual)
        read_id = title.split(None, 1)[0] if title else ""
        if only_read is not None and read_id != only_read:
            continue
        stats["ids"].append(read_id)
        stats["trc"].append(call[2])
        yield idx, read_id, seq, call[1]
        idx += 1
