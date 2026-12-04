# This script is used to run the Topsicle analysis on a set of fastq or fasta files, return telomere length. Main code.

import sys
import os
import gzip
import numpy as np
import pandas as pd
from Bio import SeqIO 
import time
import datetime
from collections import defaultdict

#for parallel 
import multiprocessing
from multiprocessing import Pool, Manager, Lock, cpu_count

import argparse

# result output
import seaborn as sns
import matplotlib.pyplot as plt
colors = sns.color_palette("colorblind",n_colors=30) 
sns.set_style("whitegrid", {'grid.color': 'grey', 'grid.linestyle': '--'})

import csv 

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
# import our package here 
from Topsicle.allsteps import *
from Topsicle.fastcore import (sniff_format, scan_file, process_read, init_worker, c_rich_pattern,
                               FLAG_OK, FLAG_NOTES)
from Topsicle.textplot import trc_length_plot

def get_log_path(args):
    # Use outputDir if available, else current directory
    log_dir = getattr(args, 'outputDir', '.')
    os.makedirs(log_dir, exist_ok=True)
    return os.path.join(log_dir, "topsicle_run.log")

def tprint(*args, **kwargs):
    msg = " ".join(str(a) for a in args)
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    line = f"[{now}] {msg}"
    print(line)
    # Log file 
    if hasattr(tprint, "logfile"):
        with open(tprint.logfile, "a") as f:
            f.write(line + "\n")

def tprint_block(text):
    """Print a multi-line block as it is (no time stamps) and copy it to the log file."""
    print(text)
    if hasattr(tprint, "logfile"):
        with open(tprint.logfile, "a") as f:
            f.write(text + "\n")

verbose = False
def vprint(*args, **kwargs):
    if verbose:
        print(*args, **kwargs)

def process_file(args, seq_loc, telo_phrase, sliding_val, pool, num_cores):
    """Analyze one FASTA/FASTQ file in a single pass.

    The main process reads the file and computes the TRC statistic for every read;
    reads that pass are written to the subset file and handed to the worker pool,
    which finds the telomere-subtelomere boundary. Results come back in file order.
    """
    tprint("subsetting raw dataset based on TRC cutoff")
    base_name = os.path.basename(seq_loc)
    file_name = os.path.splitext(base_name)[0]
    min_cutoff = args.cutoff

    seq_format, _ = sniff_format(seq_loc)
    subset_ext = "fastq" if seq_format == "fastq" else "fasta"
    subset_path = os.path.join(args.outputDir, f"{file_name}_trc_over_{min_cutoff}.{subset_ext}")

    if args.read_check:
        tprint("checking specific read:", args.read_check)

    stats = {}
    results = []
    csv_path = f'{args.outputDir}/telolengths_all.csv'
    with open(subset_path, "w") as subset_handle, open(csv_path, mode='a', newline='') as csv_file:
        writer = csv.writer(csv_file)
        tasks = scan_file(seq_loc, args.pattern, telo_phrase, min_cutoff, args.minSeqLength,
                          subset_handle=subset_handle, only_read=args.read_check,
                          threads=num_cores, stats=stats)
        if pool is None:
            finished = map(process_read, tasks)
        else:
            finished = pool.imap(process_read, tasks, chunksize=4)
        for idx, telolen, flag in finished:
            read_id, trc_val = stats["ids"][idx], stats["trc"][idx]
            row = [file_name, telo_phrase, f"{trc_val:.3f}", read_id, telolen]
            if not args.legacy:
                row.append(flag)
            writer.writerow(row)
            results.append((read_id, trc_val, telolen, flag))
            if len(results) % 200 == 0:
                csv_file.flush()

    tprint(f"Reads in file: {stats['reads']}; longer than {args.minSeqLength} bp: {stats['long_enough']}; "
           f"with TRC > {min_cutoff}: {stats['telomere']}")
    tprint(f"Temporary file with TRC more than {min_cutoff}:", subset_path)
    if args.read_check and not results:
        tprint(f"Read {args.read_check} was not found among the reads passing the TRC cutoff.")
    return results

def analysis_run(args):
    print("---- Topsicle run parameters ---")
    for k, v in vars(args).items():
        tprint(f"{k}: {v}")
    print("---------------------")

    tprint("Starting Topsicle analysis")

    # the telomere repeat has to be the C-rich strand, 5' to 3'
    fixed_pattern, strand_status = c_rich_pattern(args.pattern)
    if args.legacy:
        tprint("Running with --legacy: estimates and output files are those of Topsicle v1.1.0.")
        if strand_status == "converted":
            tprint(f"WARNING: --pattern {args.pattern} is the G-rich strand. With --legacy it is used as given, "
                   f"as in v1.1.0, and will find very few reads. Use {fixed_pattern} instead.")
    elif strand_status == "converted":
        tprint(f"NOTE: --pattern {args.pattern} is the G-rich strand. Topsicle searches the C-rich strand, "
               f"so it will use the reverse complement: {fixed_pattern}")
        args.pattern = fixed_pattern
    if strand_status == "undetermined":
        tprint(f"WARNING: --pattern {args.pattern} has as many G as C, so Topsicle cannot tell which strand it is. "
               "It is used as given. If very few reads pass, try its reverse complement.")

    os.makedirs(args.outputDir, exist_ok=True)  #make sure we have output directory

    if args.threads is not None:
        num_cores = args.threads
        tprint(f"Specified number of cores are/is: {num_cores}")
    else:
        try:
            num_cores = len(os.sched_getaffinity(0))
            tprint(f"By default, Topsicle allocates number of cores: {num_cores}")
        except AttributeError:
            num_cores = cpu_count()
            tprint(f"By default, Topsicle allocates number of cores: {num_cores}")

    output_csv = f'{args.outputDir}/telolengths_all.csv'
    tprint(f"Output will be here: {output_csv}")
    if os.path.exists(output_csv) and os.path.getsize(output_csv) > 0:
        if args.override:
            tprint(f"Output file {output_csv} already exists and will be overridden becuz having --override flag.")
            os.remove(output_csv)
        else:
            tprint(f"Output file {output_csv} already exists and is not empty. Exiting to avoid overwrite. Use --override to force overwrite.")
            sys.exit(1)   

    if args.telophrase is None:
        telo_phrases= [len(args.pattern) - 2]
        tprint(f"No telophrase provided, use kmer: {telo_phrases}")
    else:
        telo_phrases = args.telophrase if isinstance(args.telophrase, list) else [args.telophrase]
    
        
    print("---------------------")

    with open(f'{args.outputDir}/telolengths_all.csv', mode='w', newline='') as file:
        writer = csv.writer(file)
        header = ['file_number', 'phrase','trc', "readID", 'telo_length']
        if not args.legacy:
            header.append('flag')
        writer.writerow(header)
    
    phrase_to_telo = defaultdict(list)   # reads that count towards the median
    phrase_to_trc = defaultdict(list)
    phrase_to_all = defaultdict(list)    # every read, flagged or not
    phrase_to_flags = defaultdict(lambda: defaultdict(int))

    for telo_phrase in telo_phrases:
        if telo_phrase > len(args.pattern):
            tprint(f"Cannot have length of subset larger than length of pattern")
            tprint(f"Cannot get {telo_phrase}-bp cut from {len(args.pattern)}-bp pattern")
            sys.exit()
        
        if args.slide:
            sliding_val = args.slide
        else:
            sliding_val=len(args.pattern)
            
        pattern = patterns_to_search(telopattern=args.pattern, cut_length=telo_phrase)
        tprint("patterns to search:", pattern)

        filenames = []
        if not os.path.exists(args.outputDir):
            os.makedirs(args.outputDir)

        if os.path.isdir(args.inputDir):
            for root, dirs, files in os.walk(args.inputDir):
                for filename in files:
                    filenames.append(os.path.join(root, filename))
        else:
            filenames.append(args.inputDir)

        tprint("begin processing reads")
        worker_params = dict(
            origin=pattern[0], comp=pattern[1], window_size=args.windowSize, slide=sliding_val,
            trimfirst=args.trimfirst, maxlengthtelo=args.maxlengthtelo, plot=args.plot,
            rangecp=args.rangecp, rawcount=args.rawcountpattern, output_dir=args.outputDir,
            kmer_len=telo_phrase, legacy=args.legacy)
        # the main process reads the file; the remaining cores find telomere boundaries
        num_workers = max(1, num_cores - 1)
        if num_cores > 1:
            pool = Pool(processes=num_workers, initializer=init_worker, initargs=(worker_params,))
        else:
            pool = None
            init_worker(worker_params)
        try:
            out_dir = os.path.abspath(args.outputDir) + os.sep
            for seq_loc in sorted(filenames):
                if os.path.isdir(args.inputDir):
                    # an input folder may hold other files, or the output folder itself
                    if os.path.abspath(seq_loc).startswith(out_dir):
                        continue
                    if sniff_format(seq_loc)[0] is None:
                        tprint("skipping (empty, or not a FASTA/FASTQ file):", seq_loc)
                        continue
                tprint("processing file:", seq_loc)
                for read_id, trc_val, telolen, flag in process_file(args, seq_loc, telo_phrase, sliding_val, pool, num_cores):
                    phrase_to_all[telo_phrase].append(float(telolen))
                    if args.legacy or flag == FLAG_OK:
                        phrase_to_telo[telo_phrase].append(float(telolen))
                        phrase_to_trc[telo_phrase].append(float(trc_val))
                    if not args.legacy:
                        phrase_to_flags[telo_phrase][flag] += 1
        finally:
            if pool is not None:
                pool.close()
                pool.join()

        tprint("finished processing all reads")
        print("---------------------")

    # Compute medians for each telo_phrase
    telo_phrases_sorted = sorted(phrase_to_all)
    telo_phrase_medians = []
    median_telolen_list = []
    median_trc_list=[]

    inputtrc = args.cutoff

    for phrase in telo_phrases_sorted:
        if not phrase_to_telo[phrase]:
            tprint(f"k-mer: {phrase}, every read was flagged, so no median telomere length is reported. See the flag summary below.")
            continue
        median_telo = np.median(phrase_to_telo[phrase])
        median_trc = np.median(phrase_to_trc[phrase])
        telo_phrase_medians.append(phrase)
        median_telolen_list.append(median_telo)
        median_trc_list.append(median_trc)
        # telling TRC distribution and print obs 
        tprint(f"k-mer: {phrase}, with TRC >= {inputtrc}, median telomere length is {median_telo:.2f} bp")

        if len(phrase_to_telo[phrase]) >= 3:
            max_trc=max(phrase_to_trc[phrase])
            plot_path = os.path.join(args.outputDir, f"quadfit_{phrase}mer_{args.pattern}.png")
            vertex_x, vertex_y, coeffs = fit_quadratic_and_find_vertex(
                phrase_to_trc[phrase], phrase_to_telo[phrase], 
                inputtrc=inputtrc, median_trc=median_trc, save_path=plot_path)
            
            # Show the fit on the terminal, and say so when the turning point of the curve is
            # not a levelling-off point (the recommendation below is then weak).
            a_coef, b_coef = coeffs[0], coeffs[1]
            min_trc = min(phrase_to_trc[phrase])
            turning_point = -b_coef / (2 * a_coef) if a_coef != 0 else float("nan")
            picture = trc_length_plot(phrase_to_trc[phrase], phrase_to_telo[phrase], coeffs, turning_point)
            if picture:
                tprint(f"k-mer: {phrase}, telomere length against TRC for {len(phrase_to_telo[phrase])} reads:")
                tprint_block(picture)
            if not (a_coef < 0):
                tprint(f"WARNING: the turning point of the fitted curve (TRC {turning_point:.3f}) is its lowest point, "
                       "not a levelling-off point. Treat the recommended cutoff with caution.")
            elif not (min_trc <= turning_point <= max_trc):
                tprint(f"WARNING: the turning point of the fitted curve (TRC {turning_point:.3f}) lies outside the TRC "
                       f"range of the reads ({min_trc:.3f} to {max_trc:.3f}). Treat the recommended cutoff with caution.")

            if vertex_x > max_trc:
                tprint(f"Asymptotic TRC {vertex_x:.3f} is greater than max TRC, which is not expected. See plot.")
                if median_trc < 1.0:
                    tprint(f"Using median TRC value ({median_trc:.3f}) as asymptotic TRC instead.")
                    vertex_x = median_trc
                else:
                    tprint(f"Using 0.9 as asymptotic TRC instead, since asymptotic is greater than 1.0.")
                    vertex_x = 0.9
            if vertex_x < 0.4:
                tprint("Quadratic fit suggests asymptotic TRC less than 0.4. See plot with fit line")
                if max_trc < 0.4:
                    tprint(f"Maximum TRC value in data is {max_trc:.3f}, which is less than 0.4, indicating low confidence in telomere detection.")
                if vertex_x < inputtrc:
                    tprint(f"Asymptotic TRC {vertex_x:.3f} is less than input cutoff {inputtrc:.3f}. Topsicle declares input TRC (={inputtrc}) as asymptotic TRC.")
                    vertex_x = inputtrc
            
            if not (abs(vertex_x - turning_point) < 1e-9):
                tprint(f"NOTE: the turning point (TRC {turning_point:.3f}) could not be used as it is, "
                       f"so the recommended cutoff below is a fallback value ({vertex_x:.3f}).")
            tprint(f"asymptotic TRC, or recommended cutoff: {vertex_x:.3f}")

            # Get telomere lengths where TRC > vertex_x
            filtered_telolen = [
                telo for trc, telo in zip(phrase_to_trc[phrase], phrase_to_telo[phrase])
                if trc >= vertex_x
            ]
            if filtered_telolen:
                median_filtered_telolen = np.median(filtered_telolen)
                tprint(f"Median telomere length for reads with TRC cutoff >= {vertex_x:.3f}: {median_filtered_telolen:.2f} bp")
            else:
                tprint(f"No read has TRC >= {vertex_x:.3f}, please double check the data or submit log to GitHub.")
        else:
            tprint("Not enough data points to recommend TRC cutoff.")

        
    if not args.legacy:
        # Summary of problem reads: one line per reason code, then the median with and without them
        for phrase in telo_phrases_sorted:
            flags = phrase_to_flags[phrase]
            n_all, n_ok = len(phrase_to_all[phrase]), flags.get(FLAG_OK, 0)
            lines = [f"Read flags, k-mer {phrase} (column 'flag' in telolengths_all.csv):",
                     f"  {FLAG_OK:<13}{n_ok:>7}"]
            for code, note in FLAG_NOTES.items():
                lines.append(f"  {code:<13}{flags.get(code, 0):>7}   {note}")
            if n_ok:
                lines.append(f"  median telomere length: {np.median(phrase_to_telo[phrase]):.2f} bp from the {n_ok} unflagged read{'' if n_ok == 1 else 's'}")
            if n_all:
                lines.append(f"  median with flagged reads included: {np.median(phrase_to_all[phrase]):.2f} bp from {'the 1 read' if n_all == 1 else f'all {n_all} reads'}")
            tprint_block("\n".join(lines))

    return tprint("All telomere found, have a nice day.")

version = "2.0.0"
Topsicle_output_prefix = "Topsicle"

def main():
    import sys
    start_time = time.time()
    parser = argparse.ArgumentParser(description='Topsicle - Telomere length estimation from long reads', formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument('-v', '--version', action='store_true', help='Topsicle version') # get version flag
    if '--version' in sys.argv or '-v' in sys.argv:
        print(f"Topsicle version {version}")
        sys.exit(0)
    parser.add_argument('--inputDir','-i', type=str,metavar="FILE/FOLDER", help='Required, Path to the input file or directory', required=True)
    parser.add_argument('--outputDir','-o', type=str,metavar="FOLDER", help='Required, Path to the output directory', required=True)
    parser.add_argument('--pattern',metavar="CHAR", type=str, help="Required, Telomere repeat sequence, C-rich strand in 5' to 3' orientation. For e.g., in human use CCCTAA. A G-rich pattern (TTAGGG) is converted automatically", required=True)
    parser.add_argument('--minSeqLength',metavar="INT", type=int, help='Minimum length of a long read sequence that will be analyzed', default=9000)
    parser.add_argument('--rawcountpattern', action='store_true', help='Output raw count of the k-mer for each window')
    parser.add_argument('--telophrase', nargs='+', metavar="INT",type=int, help='Length of telomere k-mer to search. By default will use telomere k-mer length minus 2')
    parser.add_argument('--cutoff',metavar="FLOAT", type=float, help='TRC statistics threshold (one value)', default=0.7)
    parser.add_argument('--windowSize',metavar="INT", type=int, help='Sliding window size', default=100)
    parser.add_argument('--slide',metavar="INT", type=int, help='Window sliding step. Default is telomere k-mer length')
    parser.add_argument('--trimfirst',metavar="INT", type=int, help='Number of bases to skip at the telomere end of each read when locating the boundary (adapter or low-quality bases). The skipped bases still count towards the telomere length, and the TRC statistic is computed on the untrimmed read', default=100)
    parser.add_argument('--maxlengthtelo',metavar="INT", type=int, help='How far into each read to look for the boundary, counted from the telomere end. A telomere longer than this cannot be measured (the read is flagged no_boundary). It does not remove reads or interstitial repeats', default=20000)
    parser.add_argument('--plot', action='store_true', help='Optional, generate plot showing for each telomere read the abundance across the sequencing reead and the changepoint')
    parser.add_argument('--rangecp',metavar="INT", type=int, help='Optional, set range of changepoint plot for visualization, default is maxlengthtelo')
    parser.add_argument('--read_check',metavar="STR", type=str, help='Optional, get telomere of a specific read')
    parser.add_argument('--override','-ov', action='store_true', help='Overwrite an existing telolengths_all.csv in the output folder (the subset file of telomere reads is rewritten on every run)')
    parser.add_argument('--legacy', action='store_true', help='Reproduce the estimates and output files of Topsicle v1.1.0')
    parser.add_argument('--threads','-t',metavar="INT", type=int, help='Number of CPU cores to use (by default, all available cores)', default=None)

    # --cutoff takes one value: say so clearly if several numbers follow it
    if '--cutoff' in sys.argv:
        after = sys.argv[sys.argv.index('--cutoff') + 1:]
        given = []
        for item in after:
            if item.startswith('-') and not item[1:2].isdigit() and item[1:2] != '.':
                break
            given.append(item)
        if len(given) > 1:
            parser.error(f"--cutoff takes one value, but {len(given)} were given ({' '.join(given)}). "
                         "Run Topsicle once per cutoff.")

    args = parser.parse_args()
    tprint.logfile = get_log_path(args)
    analysis_run(args)
    end_time = time.time()
    elapsed = end_time - start_time
    print(f"Elapsed time(s): {elapsed:.2f} seconds")

if __name__ == "__main__":
    main()