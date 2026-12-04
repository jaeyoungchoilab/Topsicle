"""Check that Topsicle.fastcore with legacy=True gives exactly the same numbers as the v1.1.0 code in allsteps.py.

Run with:  python tests/test_fastcore.py     (or: pytest tests/)
Needs ruptures (only used here, as the reference for the change point).
"""
import os
import random
import sys
import tempfile

import numpy as np
import ruptures as rpt

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
from Topsicle import allsteps as old
from Topsicle import fastcore as new

COMP = str.maketrans("ACGT", "TGCA")


def mutate(seq, rate, rng):
    out = []
    for base in seq:
        r = rng.random()
        if r < rate / 3:
            out.append(rng.choice("ACGT"))
        elif r < 2 * rate / 3:
            continue
        elif r < rate:
            out.append(base + rng.choice("ACGT"))
        else:
            out.append(base)
    return "".join(out)


def make_read(rng, pattern, telo_len, total_len, rate=0.08, reverse=False, alphabet="ACGT"):
    telo = mutate((pattern * (telo_len // len(pattern) + 1))[:telo_len], rate, rng)
    rest = "".join(rng.choice(alphabet) for _ in range(max(0, total_len - len(telo))))
    seq = telo + rest
    return seq.translate(COMP)[::-1] if reverse else seq


def test_kmers():
    for pattern in ("CCCTAAA", "CCCTAA", "TTAGGG", "AAACCG", "CCCCAAAA", "TTTTAGGG"):
        for k in range(2, len(pattern) + 1):
            assert tuple(new.telomere_kmers(pattern, k)) == tuple(old.patterns_to_search(pattern, k))


def test_pattern_strand():
    assert new.c_rich_pattern("CCCTAA") == ("CCCTAA", "ok")
    assert new.c_rich_pattern("TTAGGG") == ("CCCTAA", "converted")
    assert new.c_rich_pattern("tttaggg") == ("CCCTAAA", "converted")
    assert new.c_rich_pattern("AAACCCT") == ("AAACCCT", "ok")
    assert new.c_rich_pattern("AAACCG") == ("AAACCG", "ok")
    assert new.c_rich_pattern("CGGTTT") == ("AAACCG", "converted")
    assert new.c_rich_pattern("ACGT")[1] == "undetermined"
    # the converted pattern gives the same k-mers as the C-rich pattern written by hand
    assert new.telomere_kmers(new.c_rich_pattern("TTAGGG")[0], 4) == new.telomere_kmers("CCCTAA", 4)


def test_changepoint_matches_ruptures():
    rng = np.random.default_rng(7)
    checked = 0
    for trial in range(3000):
        n = int(rng.integers(7, 400))
        kind = trial % 6
        if kind == 0:      # clean step
            y = np.r_[np.full(n // 2, 9.0), np.full(n - n // 2, 1.0)]
        elif kind == 1:    # noisy step of integers / 7 (what Topsicle really feeds in)
            b = int(rng.integers(1, n))
            y = np.r_[rng.integers(40, 90, b), rng.integers(7, 12, n - b)] / 7
        elif kind == 2:    # constant: every split ties
            y = np.full(n, float(rng.integers(1, 5)))
        elif kind == 3:    # symmetric signal: exact ties between mirrored splits
            half = rng.integers(1, 4, n // 2) / 7
            y = np.r_[half, half[::-1]]
        elif kind == 4:    # pure noise from few levels
            y = rng.integers(1, 3, n).astype(float)
        else:              # gradual decay
            y = np.round(np.linspace(12, 1, n) + rng.normal(0, 1, n), 1)
        if y.size < 7:
            continue
        expected = rpt.Binseg(model="l2").fit(np.array(y)).predict(pen=4, n_bkps=1)[0]
        assert new.single_changepoint(y) == expected, (trial, kind, n)
        checked += 1
    assert checked > 2500


def old_step2(path, read_id, pattern, k, tail, window, slide, trim, maxlen):
    res = old.bound_detect(filepath=path, read=read_id, pattern_telo=pattern, windowSize=window,
                           slide=slide, trimfirst=trim, maxlengthtelo=maxlen, cut_length=k, tail=tail)
    return res[0][1]


def test_reads_match_v110():
    rng = random.Random(11)
    settings = [  # pattern, k, window, slide, trimfirst, maxlengthtelo, cutoff
        ("CCCTAAA", 5, 100, 7, 100, 20000, 0.7),
        ("CCCTAAA", 4, 100, 6, 200, 20000, 0.4),
        ("CCCTAAA", 3, 100, 7, 100, 20000, 0.4),   # CCC / AAA overlap themselves
        ("CCCTAA", 4, 100, 6, 100, 20000, 0.5),
        ("CCCTAA", 6, 150, 10, 0, 8000, 0.3),
        ("TTAGGG", 4, 50, 3, 100, 5000, 0.4),
        ("CCCCAAAA", 6, 100, 8, 100, 20000, 0.4),
        ("CCCTAAA", 7, 30, 1, 50, 3000, 0.2),
    ]
    with tempfile.TemporaryDirectory() as tmp:
        for case, (pattern, k, window, slide, trim, maxlen, cutoff) in enumerate(settings):
            path = os.path.join(tmp, f"case{case}.fastq")
            with open(path, "w") as fh:
                for i in range(40):
                    kind = i % 5
                    total = rng.randint(9100, 16000)
                    if kind == 4:       # no telomere at all
                        seq = make_read(rng, pattern, 0, total)
                    elif kind == 3:     # low-complexity / N-containing subtelomere, lower case
                        seq = make_read(rng, pattern, rng.randint(300, 4000), total,
                                        alphabet="AACCNT").lower()
                    else:
                        seq = make_read(rng, pattern, rng.randint(150, 7000), total,
                                        rate=rng.choice([0.0, 0.05, 0.15]), reverse=(kind == 1))
                    fh.write(f"@r{i} some description\n{seq}\n+\n{'I' * len(seq)}\n")

            expected_calls = {row[0]: row for row in old.patternTRC_count(
                filepath=path, telopattern=pattern, read_length=9000, kmer=k, cutoff=cutoff)}
            stats = {}
            tasks = list(new.scan_file(path, pattern, k, cutoff, 9000, stats=stats))
            assert [t[1] for t in tasks] == list(expected_calls), (case, "step 1 read set")
            origin, comp = new.telomere_kmers(pattern, k)
            for (idx, read_id, seq, tail), trc in zip(tasks, stats["trc"]):
                assert tail == expected_calls[read_id][2]
                assert trc == expected_calls[read_id][3]
                got = new.telomere_length(seq, tail, origin, comp, window, slide, trim, maxlen, legacy=True)
                assert got == old_step2(path, read_id, pattern, k, tail, window, slide, trim, maxlen), \
                    (case, read_id)

                # per-window raw counts
                raw_old = old.rawCountPattern(filepath=path, read=read_id, pattern_telo=pattern,
                                              windowSize=window, slide=slide, trimfirst=trim,
                                              cut_length=k, minSeqLength=9000, maxlengthtelo=maxlen, tail=tail)
                starts, counts, kmers, _ = new.telomere_profile(seq, tail, origin, comp, window, slide, trim, maxlen, legacy=True)
                assert raw_old["count"].tolist() == counts.T.reshape(-1).tolist(), (case, read_id, "raw counts")
                assert raw_old["position"].tolist() == np.repeat(starts, len(kmers)).tolist()
                assert raw_old["pattern"].tolist() == kmers * starts.size


def test_default_mode_is_centred():
    """Simulated reads with a known telomere length: the default mode should not be biased,
    and the legacy mode should show the known offset of about half a window."""
    rng = random.Random(3)
    for pattern, k in (("CCCTAAA", 5), ("CCCTAA", 4)):
        origin, comp = new.telomere_kmers(pattern, k)
        err_new, err_old = [], []
        for _ in range(60):
            true_len = rng.randint(1000, 7000)
            telo = mutate((pattern * (true_len // len(pattern) + 2))[:true_len], 0.05, rng)
            seq = telo + "".join(rng.choice("ACGT") for _ in range(15000 - len(telo)))
            args = (seq, "forward", origin, comp, 100, len(pattern), 100, 20000)
            err_new.append(new.telomere_length(*args) - len(telo))
            err_old.append(new.telomere_length(*args, legacy=True) - len(telo))
        assert abs(np.median(err_new)) <= 15, (pattern, np.median(err_new))
        assert -65 <= np.median(err_old) <= -35, (pattern, np.median(err_old))


def test_read_flags():
    rng = random.Random(8)
    origin, comp = new.telomere_kmers("CCCTAAA", 5)
    rand = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    telo = lambda n: mutate(("CCCTAAA" * (n // 7 + 2))[:n], 0.05, rng)

    def flag_of(seq):
        return new.telomere_length(seq, "forward", origin, comp, 100, 7, 100, 20000, return_profile=True)[-1]

    for _ in range(10):
        # ordinary telomere read
        assert flag_of(telo(rng.randint(1000, 6000)) + rand(12000)) == new.FLAG_OK
        # telomere from end to end: no real boundary
        assert flag_of(telo(rng.randint(9500, 15000))) == new.FLAG_NO_BOUNDARY
        # telomere longer than the analysed stretch
        assert flag_of(telo(25000) + rand(8000)) == new.FLAG_NO_BOUNDARY
        # telomere, 2 kb of subtelomere, then a large interstitial repeat block
        assert flag_of(telo(3000) + rand(2000) + telo(3000) + rand(8000)) == new.FLAG_INTERNAL_GAP
        # a short interstitial block does not move the boundary, so the read is fine
        seq = telo(3000) + rand(2000) + telo(600) + rand(9000)
        assert flag_of(seq) == new.FLAG_OK
    # legacy mode has no flags
    seq = telo(3000) + rand(12000)
    assert new.telomere_length(seq, "forward", origin, comp, 100, 7, 100, 20000, return_profile=True, legacy=True)[-1] == ""


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print("ok", name)
