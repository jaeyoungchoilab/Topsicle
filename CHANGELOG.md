# Changelog

## 2.0.0

Speed, and fixes from a line-by-line check of the code against the published method
(Nguyen & Choi 2025, Genome Biology). Use `--legacy` to reproduce v1.1.0 exactly.

### Faster, same result
- The input is read once. v1.1.0 re-read the subset file for every telomere read, which made
  run time grow with the square of the number of telomere reads.
- `--threads` now helps on a single input file.
- Test runs on 2 cores: 197 s to 3.0 s on 1,734 HG002 PacBio HiFi telomere reads; 74 s to 2.4 s
  on 681 HG002 ONT telomere reads; 32 s to 3.6 s on a simulated whole-genome file of 20,000
  reads. The table is in the README.

### Changes to the estimate (not applied with `--legacy`)
- **Boundary reported at the window centre.** v1.1.0 reported the window start, which made
  every estimate about 50 bp short (simulated reads: median error -49 to -53 bp before,
  +2 to +3 bp now).
- **A k-mer with no hit in a window counts as zero.** v1.1.0 counted it as one hit. In HG002
  reads where the two rules disagree, zero was closer to the boundary of HG002's own assembly
  in 92 of 93 ONT reads and 184 of 185 PacBio HiFi reads.
- **Full window, every window tested.** The window was one base shorter than `--windowSize`,
  and only every 5th window was tested as a possible boundary.
- Together, on HG002 reads against the boundary of HG002's own assembly: median error -84 bp
  before and -29 bp now (ONT); -82 bp and -27 bp (PacBio HiFi).

### Read flags (not applied with `--legacy`)
- New `flag` column in `telolengths_all.csv`: `ok`, `no_boundary` or `internal_gap`.
  Flagged reads are left out of the median. The run ends with the number of reads per flag
  and the median with and without flagged reads.

### Checks and messages
- A G-rich `--pattern` (for example TTAGGG) is converted to the C-rich strand. In v1.1.0 it
  silently found almost no reads.
- `--cutoff` takes one value; several values stop the run with an error. In v1.1.0 the lowest
  value was used but the summary was labelled with the first.
- The recommended (asymptotic) TRC cutoff is unchanged, but Topsicle warns when the turning
  point of the fit is a trough or outside the TRC range of the reads, and prints a text plot
  of telomere length against TRC on the terminal and in the log.
- `--rawcountpattern` shows true counts.

### Fixes
- Input folder: files that are not FASTA/FASTQ are skipped, and the output folder is ignored
  when it is inside the input folder (reads were counted twice on a second run).
- The subset file of telomere reads is rewritten on every run (a stale one could crash a re-run).
- `--read_check` works with `--rawcountpattern`, and reports a read that is below the cutoff
  without crashing.

### Installation
- `ruptures` and `cython` are no longer required to run Topsicle. `ruptures` is only needed for
  the test script (`pip install -e ".[test]"`). `rapidgzip` is optional, for faster `.gz` reading.
- `matplotlib-inline` is removed from the requirements; nothing imported it.
- The minimum Python version is 3.9 (it was stated as 3.6, but the required pandas and numpy
  versions need 3.9). Tested with Python 3.9, 3.11, 3.12 and 3.13.

### Documentation
- The example outputs in `Topsicle_demo` are regenerated with version 2.0.0, and two README links that pointed to missing files are fixed.
- New tutorial, `docs/tutorial.md`: a complete run on the example reads, with each output explained.
- `--trimfirst`, `--maxlengthtelo` and `--override` are described as they behave.

## 1.1.0
- Only count telomere repeats in the correct orientation.

## 1.0.0
- First release.
