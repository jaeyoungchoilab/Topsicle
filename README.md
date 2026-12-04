<img src="Topsicle/TopsicleLogo.png" width="500">

This package is used to identify telomere boundaries and length using long-read sequencing data from ONT or PacBio platforms. 

Topsicle can analyze fasta or fastq data and outputs the estimated telomere length in a .csv file and can generate optional supplemental plots. 

### Citation
If this method has been useful, please cite us at:
Nguyen, L., & Choi, J. Y. (2025). Topsicle: a method for estimating telomere length from whole genome long-read sequencing data. *Genome Biology*, 26(1), 295.

[https://genomebiology.biomedcentral.com/articles/10.1186/s13059-025-03783-4](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-025-03783-4)

## Table of contents

* [1. Getting started](#1-getting-started)
* [2. Running Topsicle](#2-running-topsicle)
  * [2.1.1 Quick example of running Topsicle](#211-quick-example-of-running-topsicle)
  * [2.1.2 Detailed explanation of running Topsicle](#212-detailed-explanation-of-running-topsicle)
  * [2.1.3 Explanation of output](#213-explanation-of-output)
  * [2.2. Plotting and visualization of raw data(Optional)](#22-plotting-and-visualization-of-raw-data-optional)
  * [2.3. Topsicle workflow](#23-topsicle-workflow)
* [3. Troubleshooting](#3-troubleshooting)

## 1. Getting started

Topsicle needs Python 3.9 or newer. Version 2.0.0 was tested with Python 3.9, 3.11, 3.12 and 3.13.

### 1.1. From source (GitHub)

Make a new environment for this package 
```bash
python3 -m venv Topsicle   # minimum python version required is 3.9
source ./Topsicle/bin/activate
# update pip if necessary 
pip install --upgrade pip

```

Cloning the package [Topsicle](https://github.com/jaeyoungchoilab/Topsicle.git):

```bash
git clone https://github.com/jaeyoungchoilab/Topsicle.git # clone repo
```

### 1.2. Install requirements 
``` bash
cd Topsicle
pip install -e .
```

This installs the packages Topsicle needs:

```
biopython>=1.75
matplotlib>=3.3.4
numpy>=1.22.4
pandas>=2.2.0
seaborn>=0.11.2
```

Optional packages:

- `rapidgzip`: faster reading of `.gz` files, using several threads (`pip install rapidgzip`, or `pip install -e ".[fast]"`).
- `ruptures==1.1.9`: only needed to run the test script `tests/test_fastcore.py` (`pip install -e ".[test]"`). From version 2.0.0 Topsicle finds the change point itself and no longer needs `ruptures` or `cython` to run.

Verify the installation:
```bash
topsicle --help

## can also call the main.py file to run Topsicle
# python3 $TOPSICLE_PATH/main.py --help
```

## 2. Running Topsicle 

New to Topsicle? The [tutorial](docs/tutorial.md) walks through a complete run on the example reads in this repository and explains each output.

### 2.1.1: Quick example of running Topsicle

General example:
```bash
topsicle \
  --inputDir $input_dir \
  --outputDir $output_dir \
  --pattern $telo_pattern
```

Demo file example:
```bash
topsicle \
  --inputDir Topsicle_demo/data_col0_teloreg_chr \
  --outputDir Topsicle_demo/result_temp \
  --pattern CCCTAAA
```
[Topsicle_demo](Topsicle_demo) contains *A. thaliana* Col-0 reads from chromosome 1R reference genome (TAIR10, GCF_000001735.4). 

Topsicle will output: 
- a .csv file (telolength_all.csv) with the telomere lengths of each input reads passing the filtering parameters.
- a quadratic fit plot to predict optimal TRC (Telomere Repeat Count statisitcs, which reflects how confident Topsicle is in identifying whether a read was sequenced from the telomere) threshold and corresponding telomere length.

### 2.1.2: Detailed explanation of running Topsicle

Detailed example run:
```bash
topsicle \
  --inputDir $input_dir \
  --outputDir $output_dir \
  --pattern $telo_pattern \
  --minSeqLength 9000 \
  --telophrase 4 \
  --cutoff 0.4 \
  --windowSize 100 \
  --slide 6 \
  --trimfirst 200 \
  --maxlengthtelo 20000 \
  --plot \
  --rawcountpattern \
  --threads 20 \
  --override
```

Explanation of each parameter (run topsicle --help):

| Flag                | Type      | Description                                                                                       |
|------------------------------|-----------|---------------------------------------------------------------------------------------------------|
| -h, --help                   |           | Show this help message and exit                                                                    |
| --inputDir, -i               | FILE/FOLDER | Required, Path to the input file or directory                                                     |
| --outputDir, -o              | FOLDER    | Required, Path to the output directory                                                            |
| --pattern                    | CHAR      | Required, Telomere repeat sequence: the C-rich strand in 5' to 3' orientation. For e.g., in human use CCCTAA. A G-rich pattern (TTAGGG) is converted to the C-rich strand automatically and the log says so |
| --minSeqLength               | INT       | Minimum length of a long read sequence that will be analyzed (default: 9000)                              |
| --rawcountpattern            |           | Output raw count of the k-mer for each window (default: False)                             |
| --telophrase                 | INT [INT ...] | Length of telomere k-mer to search. By default will use telomere k-mer length minus 2 (default: None)            |
| --cutoff                     | FLOAT             | TRC statistics threshold, one value (default: 0.7)                        |
| --windowSize                 | INT       | Sliding window size (default: 100)                                                                |
| --slide                      | INT       | Window sliding step. Default is telomere k-mer length (default: None)                           |
| --trimfirst                  | INT       | Number of bases to skip at the telomere end of each read when locating the boundary, for adapter or low-quality bases (default: 100). The skipped bases still count towards the telomere length, and the TRC statistic is computed on the untrimmed read |
| --maxlengthtelo              | INT       | How far into each read to look for the boundary, counted from the telomere end (default: 20000). A telomere longer than this cannot be measured and the read is flagged `no_boundary`. It does not remove reads or interstitial repeats |
| --plot                       |           | Optional, generate plot showing for each telomere read the abundance across the sequencing reead and the change point (default: False)                         |
| --rangecp                    | INT       | Optional, set range of changepoint plot for visualization, default is maxlengthtelo (default: None)         |
| --read_check                 | STR       | Optional, get telomere of a specific read (default: None)                                                   |
| --override, -ov              |           | Overwrite an existing telolengths_all.csv in the output folder (default: False). The subset file of telomere reads is rewritten on every run |
| --legacy                     |           | Reproduce the estimates and output files of Topsicle v1.1.0 (default: False). See [4. Versions](#4-versions-and-reproducing-published-results) |
| --threads, -t                | INT       | Number of CPU cores to use (default: all available cores). One core reads the file, the others find telomere boundaries, so this speeds up a single input file |
| --version, -v               |        |  Show program's version number and exit                                         |

#### Speed

Topsicle reads each input file once and uses all `--threads` on that one file, so there is no need to split a FASTQ into parts. For `.gz` input most of the run time is decompression. Installing [rapidgzip](https://github.com/mxmlnkn/rapidgzip) (`pip install rapidgzip`) is optional and lets Topsicle decompress with several threads; without it Topsicle uses python-isal or `pigz` if present, and otherwise Python's gzip module.

Run time of version 2.0.0 against version 1.1.0 on the same files (wall-clock time, 2 CPU cores, default settings):

| Test file | Reads in file | Telomere reads | v1.1.0 | v2.0.0 |
|-----------|---------------|----------------|--------|--------|
| Human HG002 PacBio HiFi telomere reads (`.fa.gz`) | 4,253 | 1,734 | 197 s | 3.0 s |
| Human HG002 ONT telomere reads (`.fa.gz`) | 1,299 | 681 | 74 s | 2.4 s |
| Simulated whole-genome ONT file (`.fastq.gz`, 335 Mb) | 20,000 | 300 | 32 s | 3.6 s |
| Simulated telomere-rich file (`.fastq`) | 4,000 | 1,494 | 260 s | 2.7 s |

Each v2.0.0 time includes about 2 seconds of start-up. In version 1.1.0 the run time grew with the square of the number of telomere reads, because the subset file was read again for every telomere read; in version 2.0.0 it grows in step with the size of the input. The HG002 files are the telomere read sets that ship with [Telogator2](https://github.com/zstephens/telogator2) as test data. Full-size whole-genome datasets have not been timed.

### 2.1.3 Explanation of output
Topsicle will output a .csv file containing the read ID and telomere length of all reads in the --inputDir that passed filtering.

#### Quick summary
Main outputs of interest.
- [$telolengths_all.csv](Topsicle_demo/telolengths_all.csv): Output file with file number, IDs of reads in that file, and telomere length.
- [$output.fastq](Topsicle_demo/result_justone/Col-0-6909_GWHBDNP00000001.1_nano_right.fastq_trc_over_0.7.fastq): Reads that passed TRC threshold.
- [$log file](Topsicle_demo/result_justone/topsicle_run.log): Prints input parameter values and output logs.
- [$quadratic fit plot](Topsicle_demo/quadfit_5mer_CCCTAAA.png): Quadratic plot of Telomere Repeat Count values (x-axis) and telomere length (y-axis). Red line shows the line of best fit using a quadratic model and green dot is where change in telomere length estimates is lowest.

Additional optional outputs based on flags: 
- [$read.png](Topsicle_demo/result_justone/plot_4_1.png): Plot showing mean telomere repeat count by window and the telomere-subtelomere boundary point for each read (flag **--plot**).
Example **mean window change plot** of a sequencing read:
![Mean window](Topsicle_demo/result_justone/plot_4_1.png)
The red line indicate the estimated telomere-subtelomere boundary point.

- [$read.csv](Topsicle_demo/result_justone/rawcount_4_1.csv): Raw count output used for calculating the sliding window and mean telomere repeat count (flag **--rawcountpattern**)

#### Detailed summary
Example output: [$telolengths_all.csv](Topsicle_demo/telolengths_all.csv) 

Main output of Topsicle and updates in real time while Topsicle is running. 
- file_number: Name of the input file(s) in the directory.
- phrase: The phase of the k-mer used for searching. By default, if the telomere pattern is 6-bp long, Topsicle will find 4-mer patterns (phrase = 4).
- trc: Telomere repeat count value of that read. This statistics is used for determining reads sequenced from the telomere (see the publication). 
- readID: ID of read.
- telo_length: Estimated telomere length of read.
- flag: Whether the estimate for this read can be trusted. Flagged reads stay in the file but are left out of the median.
  - `ok`: the read counts towards the median.
  - `no_boundary`: there is no clear drop in telomere repeat density at the reported boundary (the density after it is still more than half of the density before it). This happens when the read is telomere from end to end, or when the telomere is longer than `--maxlengthtelo`. The reported length of such a read is not meaningful.
  - `internal_gap`: the reported telomere contains a stretch of 500 bp or more with almost no telomere repeats (less than 10% of the repeat density of the rest). This is what an interstitial telomere repeat block lying after the true boundary looks like, in which case the reported length is too long. A stretch of sequencing errors inside a true telomere looks the same, so some flagged reads are in fact fine.

At the end of the run the log lists the number of reads with each flag, and the median telomere length with and without the flagged reads.

Additional log file: [$output.log](Topsicle_demo/log_topsicle_demo.log)
- Information about resources used (number of cores, time, location of output)
- Real-time update
- Hard-choice TRC cutoff and median of telomere length if using this cutoff (the line containing `median telomere length is`)
- Asymptotic TRC cutoff (the line starting `asymptotic TRC, or recommended cutoff`) and corresponding median telomere length (the line after it). The asymptotic TRC is recommended if a hard-choice TRC cutoff can not be initially determined. 
- A small text plot of telomere length against TRC, with the fitted curve (`*`) and its turning point (`^`). The asymptotic TRC cutoff is the turning point of this curve. Topsicle prints a warning when the turning point is the lowest point of the curve or lies outside the TRC range of the reads, because the recommended cutoff is then not reliable.
- Summary of read flags (see above)

If there is no line with "**All telomere found, have a nice day**" then Topsicle did not examine all possible reads in the raw data. The user can rerun the process or pick up the previous run by analyzing the smaller dataset containing reads that potentially have telomeres, named in the log line starting `Temporary file with TRC more than`. 

It is recommended to provide more resources and have a strict TRC cutoff value as well (any TRC > 0.7 will be strict). Also see section [3. Troubleshooting](#3-troubleshooting). 

### 2.2: Plotting and visualization of raw data (Optional)
Plot telomere k-mer matches in the sequencing read and a heatmap counting the different phases of the telomere k-mer. We recommend to use as input data the reads that have passed the filters from Topsicle and used for estimating the telomere length.

As a note, this option is not developed to be called directly yet, so we still need to call it using python3 $TOPSICLE_PATH/overview_plot.py as below:

```bash
python3 $TOPSICLE_PATH/overview_plot.py \
  --inputDir "$input_dir" \
  --outputDir "$output_dir" \
  --pattern $telo_pattern \
  --minSeqLength 9000 \
  --telophrase 4 \
  --recfindingpattern \
  --rawcount
```

**Descriptive plot** displaying telomere repeat counts in the first 40 reads: 

<img src="Topsicle_demo/result_justone/descriptive_plot_1.png" width="500">

**Heatmap** displaying telomere repeat count by telomere k-mers of different phases:

<img src="Topsicle_demo/result_justone/heatmap_1.png" width="450">



### 2.3: Topsicle workflow 

1. We have a telomere pattern that we want to identify length (for example, the telomere pattern of Arabidopsis thaliana Col-0 strand is "CCCTAAA"). Since the initial telomere pattern has 7 base pairs (7-bp) and long read sequence methods (Oxford Nanopore Technologies, PacBio HiFi,...) can have  sequencing errors, identifying a k-mer (a subset) of that 7-bp pattern will be less specific than finding the whole 7-bp. Topsicle generates k-mers (or phrases, or subsets) of that pattern, by default, 5-bp from a 7-bp (--telophrase). Let's call them "k-mer patterns" and perform analysis on them. 

The user can provide the most abundant pattern from tools such as Tandem Repeats Finder, tidk, or by checking reads that align to the chromosome ends of the reference genome, which are likely to have telomere. Topsicle can also recognize the k-mer pattern by itself, by using the flag --recfindingpattern, see [Optional visualization step](#22-plotting-and-visualization-optional). Also see [3.0. Telomere pattern tips](#30-telomere-pattern-tips).

User can provide multiple telomere patterns by using the pipe ("|"), such as "AAACCCG|AAACCG", but this feature is not fully tested in this version yet. 

2. [Optional visualization step](#22-plotting-and-visualization-optional): This step provides an initial visual analysis of the input sequences.

This optional step is used to see if the input reads contain the telomere repeat. It will return plots with the location of the telomere pattern found in that read. A heatmap can also be generated for observation of tandem repeats that we can expect to have in the dataset. By default, it will return a description plot of positions of k-mer patterns for a read, and in addition, using -recfindingpattern option will generate a heatmap (k-mer profile) and let us know which k-mer from the telomere pattern is abundant and what errors are commonly found within this read. Along with the heatmap, the parameter -rawcount will extract the count of each k-mer and its match in case we want to know exactly how many matches are at each position. 

It is advised to run this supplemental function prior to running the main function to have an overview of observations of species and their reads before finding the telomere length.  

**Executing Topsicle**

3. Step 1. TRC filtering: If read is sequenced from the telomere, the first 1000bp of that read should contain telomere repeat k-mers. The count of this initial telomere repeat k-mers (i.e., TRC statistics) will be used for filtering candidate telomere sequencing reads. Reads with a threshold TRC value (--cutoff) will be analyzed for downstream. In case a threshold can't be determined, Topsicle can calculate an automatic threshold using the asymptotic method (see manuscript for details) and calculate the telomere length.

4. Step 2. Telomere length calculation: After identifying potential read that has telomere, Topsicle finds how long is that telomere by sliding (--slide) through window (--windowSize) and measuring the mean of number of patterns found within that window, and returning the boundary point between telomere and non-telomere regions based on changepoint algorithm.

5. Optional step 3: If we want to know what kmer-bp pattern is most found within a window (kmer has to smaller than initial length of telomere pattern), we use the flag --rawcountpattern to return a .csv file with position of window start, pattern, and number of pattern found in that window. 

7. See [2.1.3 Explanation of output](#213-explanation-of-output) for output explanations

## 3. Troubleshooting

### 3.0. Telomere pattern

Telomere repeat sequence that will be searched in the long read data need to be:

1) 5' to 3' orientation
2) The telomere C-strand sequence
3) Assumes the subtelomere is in the 3' end

For example if input telomere pattern for -pattern parameter is **AACCCT** (i.e. mammalian telomere sequence) it assumes the following telomere sequence structure

5' AACCCTAACCCTAACCCTAACCCTAACCCTAACCCTNNNNNNNNNNNNNNNNNNNNNNNNN 3' (subtelomere)

and

3' (subtelomere)
NNNNNNNNNNNNNNNNNNNNNAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGG  5'

Here are example telomere sequences that were used as input sequence in our published study:

- Human: CCCTAA 
- A. thaliana: AAACCCT
- Mimulus verbenaceus: AAACCG 

From version 2.0.0, if the G-rich strand is given instead (for example TTAGGG), Topsicle converts it to the C-rich strand and says so in the log. With `--legacy` the pattern is used as given.

We highly recommend the user to generate [heatmap profile](#22-plotting-and-visualization-of-raw-data-optional) and check the input telomere sequence.


### 3.1. The code runs but no output

1. Check telomere pattern 

See [3.0. Telomere pattern](#30-telomere-pattern) for details.

2. Check flags and input:

Sometimes, input can be missing or in the wrong format, and the code will not have any output then. A missing flag can be a reason for not being able to run as well. Providing a higher value of TRC (such as TRC > 0.6) can help, too. 

### 3.2. Run out of memory 
1. Check if you printed out so many plots or not (with the flag --plot)

2. Double-check the memory allowance 

### 3.3: Not enough resources
This issue usually appears when running whole genome analysis but using fewer than 6 cores in 24 hours for testing files that are more than 20GB and/or more than 1 million reads (observations based on testing trials on KU HPC)
1. It is recommended to have more resources allocated - maybe more cores, more time, or both. From version 2.0.0 Topsicle reads each file once and uses all `--threads` on it, so splitting a large file into parts is no longer needed.
2. Using a conservative TRC cutoff (for example, TRC > 0.7) can help reduce the number of reads that Topsicle has to analyze.
3. If the analysis keeps cancelling after several attempts, please keep in mind that even though Topsicle returns some results in the telolength_all.csv file, it might not look through and contain results from every read with telomere and their length. However, this file should provide some information. We also recommend submitting an issue request on GitHub if this keeps happening.

**Note:** It will echo **"All telomere found, have a nice day."** when Topsicle checked all reads in the dataset. It is highly recommended to have a log file and look for this line when running Topsicle on a big dataset.

## 4. Versions and reproducing published results

The results in Nguyen & Choi (2025) were produced with the manuscript version of Topsicle archived on Zenodo ([10.5281/zenodo.15576160](https://doi.org/10.5281/zenodo.15576160)). Later versions can give slightly different numbers.

- **v1.1.0** only counts telomere repeats in the correct orientation. At some settings it selects slightly different reads than v1.0.0.
- **v2.0.0** is much faster and changes how the boundary is located, so every estimate moves slightly (typically about 50 to 80 bp longer). See [CHANGELOG.md](CHANGELOG.md) for the full list and the reason for each change.

To get exactly the estimates and output files of v1.1.0 with the speed of v2.0.0, add `--legacy`:

```bash
topsicle --inputDir $input_dir --outputDir $output_dir --pattern CCCTAAA --legacy
```

`tests/test_fastcore.py` checks that `--legacy` matches the v1.1.0 code (run `python tests/test_fastcore.py`; it needs `ruptures`).
