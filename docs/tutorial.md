# Topsicle tutorial

In this tutorial you will learn the basics of Topsicle by analysing a small example dataset that is included in this repository. It takes about ten minutes.

You will:

1. [Install Topsicle and check that it runs](#1-install-topsicle-and-check-that-it-runs)
2. [Run Topsicle on the example reads](#2-run-topsicle-on-the-example-reads)
3. [Read the main output file](#3-read-the-main-output-file)
4. [Read the summary at the end of the run](#4-read-the-summary-at-the-end-of-the-run)
5. [Look at how the boundary was placed in a single read](#5-look-at-how-the-boundary-was-placed-in-a-single-read)
6. [Choose settings for your own species](#6-choose-settings-for-your-own-species)
7. [Use case A: raw whole-genome reads, no reference genome](#7-use-case-a-raw-whole-genome-reads-no-reference-genome)
8. [Use case B: reads from chromosome ends, using an alignment](#8-use-case-b-reads-from-chromosome-ends-using-an-alignment)
9. [Common problems](#9-common-problems)

The outputs shown here were produced with Topsicle 2.0.0.

## Two ways to use Topsicle

Topsicle always takes sequencing reads (FASTA or FASTQ) as input. There are two common ways to get those reads, and they answer slightly different questions.

| | A. Raw reads | B. Chromosome-end reads from an alignment |
|---|---|---|
| What you give Topsicle | All reads of a whole-genome sequencing run | Only the reads that align to the ends of the chromosomes |
| Reference genome | Not needed | Needed, assembled up to the telomeres |
| Extra tools | None | An aligner and samtools, to pull out the reads first |
| What you get | One telomere length for the sample | A telomere length for each chromosome end |
| Good for | Any species, including those without a genome assembly | Comparing chromosome ends, or keeping out telomere-like repeats from elsewhere in the genome |

Topsicle runs in exactly the same way in both cases; only the reads you hand it differ. Steps 1 to 6 below teach the basics on a small example and apply to both. Steps 7 and 8 then show each use case from start to finish.

## The example dataset

`Topsicle_demo/data_col0_teloreg_chr/` holds one small FASTQ file with 44 Oxford Nanopore reads from *Arabidopsis thaliana* Col-0. The reads come from the right end of chromosome 1, so many of them contain a telomere followed by subtelomere sequence. They are chromosome-end reads of the kind described in use case B.

The *A. thaliana* telomere repeat is `CCCTAAA` (the C-rich strand, written 5' to 3').

## 1. Install Topsicle and check that it runs

```bash
git clone https://github.com/jaeyoungchoilab/Topsicle.git
cd Topsicle
python3 -m venv topsicle_env
source topsicle_env/bin/activate
pip install -e .
topsicle --version
```

```
Topsicle version 2.0.0
```

All commands below are run from the `Topsicle` folder.

## 2. Run Topsicle on the example reads

Topsicle needs three things: the input (a file or a folder of FASTA/FASTQ files), an output folder, and the telomere repeat.

```bash
topsicle \
  --inputDir Topsicle_demo/data_col0_teloreg_chr \
  --outputDir tutorial_out \
  --pattern CCCTAAA
```

Topsicle first prints the settings it is using, then works through the reads in two steps.

**Step 1: find the telomere reads.** For every read longer than `--minSeqLength` (default 9,000 bp), Topsicle counts telomere repeat k-mers in the first and the last 1,000 bp. This count, scaled so that a perfect telomere scores about 1, is the TRC (telomere repeat count). Reads with a TRC above `--cutoff` (default 0.7) are kept.

```
[time] Reads in file: 44; longer than 9000 bp: 36; with TRC > 0.7: 17
```

So 36 of the 44 reads were long enough, and 17 of those start or end with telomere repeats.

**Step 2: measure the telomere in each of those reads.** Topsicle slides a window along the read from its telomere end, counts telomere k-mers in each window, and looks for the place where the count drops. That place is the boundary between telomere and subtelomere, and its distance from the end of the read is the telomere length.

The output folder now holds:

| File | What it is |
|------|------------|
| `telolengths_all.csv` | The main result: one line per telomere read |
| `topsicle_run.log` | Everything that was printed on the terminal |
| `Col-0-..._trc_over_0.7.fastq` | The telomere reads that passed step 1 |
| `quadfit_5mer_CCCTAAA.png` | Telomere length against TRC, with a fitted curve |

## 3. Read the main output file

```bash
head -6 tutorial_out/telolengths_all.csv
```

```
file_number,phrase,trc,readID,telo_length,flag
Col-0-6909_GWHBDNP00000001.1_nano_right.fastq,5,0.819,ERR11436636.60645,2348,ok
Col-0-6909_GWHBDNP00000001.1_nano_right.fastq,5,0.791,ERR11436636.163616,3062,ok
Col-0-6909_GWHBDNP00000001.1_nano_right.fastq,5,0.826,ERR11436636.172618,2810,ok
Col-0-6909_GWHBDNP00000001.1_nano_right.fastq,5,0.707,ERR11436636.172767,2369,internal_gap
Col-0-6909_GWHBDNP00000001.1_nano_right.fastq,5,0.784,ERR11436636.184435,1739,ok
```

| Column | Meaning |
|--------|---------|
| `file_number` | The input file the read came from |
| `phrase` | The k-mer length used to search for the repeat (5 here: the repeat is 7 bp long, and the default is the repeat length minus 2) |
| `trc` | The TRC of the read from step 1 |
| `readID` | The name of the read |
| `telo_length` | The telomere length of this read, in bp |
| `flag` | Whether the estimate can be trusted (see below) |

The `flag` column has three possible values:

- `ok`: the read counts towards the median.
- `no_boundary`: Topsicle found no clear drop in telomere repeats (the repeat density after the reported boundary is still more than half of the density before it). The read may be telomere from end to end, or its telomere may be longer than `--maxlengthtelo`. The length reported for such a read is not meaningful.
- `internal_gap`: the telomere contains a stretch of 500 bp or more with almost no telomere repeats (less than 10% of the repeat density of the rest). This can mean that a second block of telomere-like repeats lies beyond the true boundary, which makes the reported length too long. It can also be a stretch of sequencing errors inside a real telomere.

Flagged reads stay in the file, but they are left out of the median.

## 4. Read the summary at the end of the run

The last part of the terminal output (and of `topsicle_run.log`) summarises the sample.

**The median telomere length**

```
[time] k-mer: 5, with TRC >= 0.7, median telomere length is 2148.50 bp
```

This is the main result for the sample: the median over the 16 reads flagged `ok`.

**Telomere length against TRC**

```
[time] k-mer: 5, telomere length against TRC for 16 reads:
 3.1k|         #
     |#               #
     |******             #
     |     #************               *******
     |                  ***************
 1.7k|        #
     |
     |
     |               #
     |
     |
 0.0k|
     +----------------------------------------
                               ^
      0.74                                0.94
      TRC   . : # reads   * fit   ^ turning point
[time] WARNING: the turning point of the fitted curve (TRC 0.872) is its lowest point, not a levelling-off point. Treat the recommended cutoff with caution.
[time] asymptotic TRC, or recommended cutoff: 0.872
[time] Median telomere length for reads with TRC cutoff >= 0.872: 1945.50 bp
```

Each `.`, `:` or `#` is one or more reads (darker means more reads), placed by its TRC (left to right) and its telomere length (bottom to top). The line of `*` is a curve fitted through the reads, and `^` marks where that curve turns around.

Topsicle uses the turning point to suggest a TRC cutoff, for cases where you do not know which cutoff to choose. The suggestion is only useful when the reads show telomere length rising with TRC and then levelling off. Here there are just 16 reads and no such pattern, so Topsicle prints a warning. With a small dataset like this one, use the median from the cutoff you chose (2,148.5 bp) and ignore the suggestion. The same plot is saved as `quadfit_5mer_CCCTAAA.png`.

**The flag summary**

```
Read flags, k-mer 5 (column 'flag' in telolengths_all.csv):
  ok                16
  no_boundary        0   no clear drop in repeat density at the boundary
  internal_gap       1   long stretch with almost no repeats inside the telomere
  median telomere length: 2148.50 bp from the 16 unflagged reads
  median with flagged reads included: 2159.00 bp from all 17 reads
[time] All telomere found, have a nice day.
```

One read was flagged. Leaving it out changed the median by about 10 bp. If many reads are flagged, look at a few of them as described in the next step.

The line `All telomere found, have a nice day.` means that Topsicle went through every read. If it is missing from the log, the run did not finish.

## 5. Look at how the boundary was placed in a single read

To see what Topsicle did with one read, give its name with `--read_check` and add `--plot`:

```bash
topsicle \
  --inputDir Topsicle_demo/data_col0_teloreg_chr \
  --outputDir tutorial_one_read \
  --pattern CCCTAAA \
  --read_check ERR11436636.60645 \
  --plot --rangecp 6000
```

This writes `tutorial_one_read/plot_5_1.png`:

![A read flagged ok](img/tutorial_read_ok.png)

The black line is the number of telomere k-mers in each 100 bp window, going from the telomere end of the read (left) into the read. It stays high for about 2,300 bp and then falls to almost zero. The red dashed line is the boundary that Topsicle reports: 2,348 bp. `--rangecp 6000` only sets how much of the read the plot shows.

Now the read that was flagged `internal_gap`:

```bash
topsicle \
  --inputDir Topsicle_demo/data_col0_teloreg_chr \
  --outputDir tutorial_flagged_read \
  --pattern CCCTAAA \
  --read_check ERR11436636.172767 \
  --plot --rangecp 6000
```

![A read flagged internal_gap](img/tutorial_read_internal_gap.png)

This read has two stretches inside the telomere where the repeats almost disappear, one of them about 500 bp long. Its boundary (2,369 bp) is close to that of the other reads from the same chromosome end, so the gaps are most likely stretches of sequencing errors and not real subtelomere. Topsicle cannot tell that from one read, which is why it flags the read and leaves the decision to you.

Adding `--rawcountpattern` also writes the count of every k-mer in every window (`rawcount_5_1.csv`), if you want to look at the numbers behind the plot.

## 6. Choose settings for your own species

**`--pattern`: the telomere repeat.** Give the C-rich strand, 5' to 3': `CCCTAA` for human and other vertebrates, `CCCTAAA` for most plants. Any rotation works (`AAACCCT` is the same as `CCCTAAA`). If you give the G-rich strand (`TTAGGG`), Topsicle converts it and says so in the log (with `--legacy` the pattern is used as given).

With `--pattern CCCTAA`, Topsicle treats a read as a telomere read when it looks like one of these two, written 5' to 3':

```
5' CCCTAACCCTAACCCTAACCCTAA...NNNNNNNNNNNNNNNN 3'   telomere at the start of the read, then subtelomere
5' NNNNNNNNNNNNNNNN...TTAGGGTTAGGGTTAGGGTTAGGG 3'   subtelomere, then telomere at the end of the read
```

The second read is the same kind of molecule sequenced from the other strand. A read with the repeats the other way round (`TTAGGG` at its start, or `CCCTAA` at its end) is not counted.

**`--telophrase`: the k-mer length.** Topsicle searches for all k-mers of the repeat, not for the whole repeat, so that a sequencing error does not hide a repeat. The default is the repeat length minus 2. Shorter k-mers tolerate more sequencing errors.

**`--cutoff`: the TRC cutoff.** A lower cutoff keeps more reads but lets in more reads that are not from a telomere. 0.7 (the default) is strict; 0.4 was used for most analyses in the Topsicle paper.

**`--minSeqLength`: the shortest read to analyse.** A read has to be long enough to reach through the telomere into the subtelomere. The default is 9,000 bp.

**`--maxlengthtelo`: how far into the read to look.** The default is 20,000 bp. If your species has telomeres longer than that, raise it; otherwise those reads cannot be measured and are flagged `no_boundary`.

Settings used in the Topsicle paper (Nguyen & Choi 2025; see its Methods for details):

| Species | `--pattern` | `--telophrase` | `--cutoff` | `--maxlengthtelo` |
|---------|-------------|----------------|------------|-------------------|
| *Arabidopsis thaliana* | `AAACCCT` | 4 | 0.4 | 20000 |
| Maize | `AAACCCT` | 5 | 0.4 | 60000 |
| *Mimulus* | `AAACCG` | 4 | 0.4 | 20000 |
| Human (whole-genome reads) | `CCCTAA` | 4 | 0.7 | 20000 |

For example, the *A. thaliana* settings on the example reads:

```bash
topsicle \
  --inputDir Topsicle_demo/data_col0_teloreg_chr \
  --outputDir tutorial_paper_settings \
  --pattern AAACCCT --telophrase 4 --cutoff 0.4
```

```
[time] Reads in file: 44; longer than 9000 bp: 36; with TRC > 0.4: 27
[time] k-mer: 4, with TRC >= 0.4, median telomere length is 2201.00 bp
```

The lower cutoff and shorter k-mer keep 27 reads instead of 17.

### Not sure which repeat? Check your reads (optional)

If you are not sure which repeat your species has, tools such as Tandem Repeats Finder or tidk report the most abundant repeats, and reads that align to the chromosome ends of a reference genome are likely to carry it.

You can then check a candidate repeat against your reads with `overview_plot.py`. It is a separate script in the top folder of the repository, and is run with `python3`:

```bash
python3 overview_plot.py \
  --inputDir Topsicle_demo/data_col0_teloreg_chr \
  --outputDir tutorial_repeat_check \
  --pattern CCCTAAA \
  --recfindingpattern --rawcount
```

The script takes the reads with a TRC above 0.7 (17 of the example reads) and writes:

| File | What it is |
|------|------------|
| `descriptive_plot_1.png` | Where the repeat is found along each read (at most 40 reads are drawn) |
| `heatmap_1.png` | Written with `--recfindingpattern`: which bases follow each k-mer of the repeat |
| `heatmap_rawcount_1.csv` | Written with `--rawcount`: the matches behind the heatmap, one per line |

The descriptive plot for the example reads:

<img src="../Topsicle_demo/result_justone/descriptive_plot_1.png" width="500">

Each line is one read, and each mark is one copy of the repeat. Blue reads carry the telomere at their start (the C-rich strand); orange reads carry it at their end (the G-rich strand) and are drawn from that end. In a read from a telomere the marks are dense for the length of the telomere and then stop.

The heatmap:

<img src="../Topsicle_demo/result_justone/heatmap_1.png" width="450">

Each column is one k-mer of the repeat (5-mers here), and each row is the pair of bases that follows it in the reads. A 5-mer and the next 2 bases make up one 7 bp repeat, so the right repeat gives one dark cell in every column: `AAACC` is followed by `CT`, `AACCC` by `TA`, and so on, which spells out the repeat. If the dark cells are missing, or spell a different sequence, the pattern does not fit your reads. The paler cells are sequencing errors and variants of the repeat.

## 7. Use case A: raw whole-genome reads, no reference genome

This is the simplest way to use Topsicle. Give it all the reads of a sequencing run, and it finds the telomere reads by itself (step 1 of the method) and measures them.

```bash
topsicle \
  --inputDir my_sample.fastq.gz \
  --outputDir my_sample_topsicle \
  --pattern CCCTAAA --telophrase 4 --cutoff 0.4 \
  --threads 8
```

The result is one telomere length for the sample: the median over all telomere reads, whichever chromosome end they come from.

- The input can be FASTQ or FASTA, gzipped or not.
- You do not need to split the file. Topsicle reads it once, from start to finish, and uses the other cores to measure telomere reads as it finds them.
- For gzipped input, most of the time goes into decompression. Installing the optional package `rapidgzip` (`pip install rapidgzip`) lets Topsicle decompress on several cores.
- `telolengths_all.csv` is written as the run goes, so you can look at it before the run ends. The summary and the line `All telomere found, have a nice day.` appear only at the end.
- The telomere reads that passed step 1 are saved in the output folder (`my_sample.fastq_trc_over_0.4.fastq`). If you want to try other settings for the boundary step, you can run Topsicle again on that small file.
- To analyse several samples, run Topsicle once per file, each with its own output folder.

Because no reference is used, any read that starts or ends with telomere repeats is counted. If your species has long blocks of telomere-like repeats away from the chromosome ends, some of those reads can pass. A stricter `--cutoff` reduces this, and use case B avoids it.

## 8. Use case B: reads from chromosome ends, using an alignment

If your species has a genome assembly that reaches the telomeres, you can first align the reads to it and keep only the reads that land on the chromosome ends. Topsicle is then run on those reads. This gives a telomere length for each chromosome end.

Topsicle does not read alignment files (BAM) itself. The alignment is only used to pick the reads; they are handed to Topsicle as FASTQ. You need [minimap2](https://github.com/lh3/minimap2) and [samtools](https://github.com/samtools/samtools).

The commands below use *A. thaliana* as the example. `genome.fa` is the genome assembly (not gzipped) and `reads.fastq.gz` holds the reads.

**1. Align the reads and sort the alignment**

```bash
minimap2 -L -ax map-ont -t 8 genome.fa reads.fastq.gz | samtools sort -o reads.bam
samtools index reads.bam
```

Use `-ax map-ont` for Oxford Nanopore reads and `-ax map-pb` or `-ax map-hifi` for PacBio reads.

**2. List the chromosome ends**

This makes a list with the first and the last 4,000 bp of every chromosome, the window used in the Topsicle paper. `grep -v` leaves out sequences that are not nuclear chromosomes (here the mitochondrion and chloroplast); change the names to match your assembly.

```bash
samtools faidx genome.fa
grep -v -E 'ChrM|ChrC' genome.fa.fai | \
  awk -v w=4000 '{print $1":1-"w"\t"$1"_left"; print $1":"$2-w+1"-"$2"\t"$1"_right"}' > chr_ends.txt
head -4 chr_ends.txt
```

```
Chr1:1-4000	Chr1_left
Chr1:32536123-32540122	Chr1_right
Chr2:1-4000	Chr2_left
Chr2:22213085-22217084	Chr2_right
```

**3. Write the reads of each chromosome end to its own FASTQ file**

```bash
mkdir chr_end_reads
while read region name; do
  samtools view -b -F 0x900 reads.bam "$region" | samtools fastq - | gzip > chr_end_reads/${name}.fastq.gz
done < chr_ends.txt
```

`-F 0x900` keeps each read once, with its full sequence, by leaving out secondary and supplementary alignments.

**4. Run Topsicle on the folder**

```bash
topsicle \
  --inputDir chr_end_reads \
  --outputDir chr_end_topsicle \
  --pattern CCCTAAA --telophrase 4 --cutoff 0.4
```

Topsicle analyses every file in the folder and writes all reads to one `telolengths_all.csv`. The first column, `file_number`, holds the name of the file each read came from, which here is the chromosome end. Files without reads are skipped.

**5. Summarise by chromosome end**

```bash
python3 -c "
import pandas as pd
d = pd.read_csv('chr_end_topsicle/telolengths_all.csv')
print(d[d.flag == 'ok'].groupby('file_number').telo_length.agg(['count', 'median']))"
```

As a test, the 44 example reads of this repository were aligned to the Col-CEN v1.2 assembly of Col-0 and taken through these five steps. 40 of them fell in the window at the right end of chromosome 1, and 25 of those were telomere reads:

```
                  count  median
file_number                    
Chr1_right.fastq     25  2257.0
```

With a whole-genome dataset you get one line per chromosome end. The median printed at the end of the Topsicle run is then the median over all chromosome ends together.

Things to keep in mind:

- The assembly has to include the telomeres. If a chromosome end of the assembly stops short of the telomere, the window holds ordinary sequence and that end gets few or no telomere reads.
- Some chromosome ends cannot be measured this way. In *A. thaliana* the left ends of chromosomes 2 and 4 carry ribosomal DNA repeats next to the telomere, and they usually give no estimate.
- The window size is a choice. 4,000 bp suits *A. thaliana*, where telomeres are about 2 to 4 kb long. For a species with longer telomeres use a wider window (change `w=4000`).
- A chromosome end with only a few reads gives an unreliable median. Check the `count` column.
- In the Topsicle paper, estimates from whole-genome reads and from chromosome-end reads agreed closely for ten human samples (r = 0.97), so use case A is a good choice when you only need one number per sample.

## 9. Common problems

**Very few or no reads pass.** Check the repeat (`--pattern`) first. Then try a lower `--cutoff` (for example 0.4) or a shorter k-mer (`--telophrase`). If your reads are short, lower `--minSeqLength`; the log line `Reads in file: ...; longer than ... bp: ...` shows how many reads were long enough.

**Many reads are flagged `no_boundary`.** The telomeres may be longer than `--maxlengthtelo` (raise it), or the reads may be too short to reach the subtelomere.

**Many reads are flagged `internal_gap`.** Plot a few of them (step 5). If the reads show a telomere, a clear gap, and then another long block of repeats, your species may have telomere-like repeats close to the chromosome ends, and the flagged lengths are too long. If the gaps are short dips inside an otherwise continuous telomere, they are more likely sequencing errors.

**The log does not end with `All telomere found, have a nice day.`** The run stopped before Topsicle had gone through every read, for example because the job ran out of time. The reads already written to `telolengths_all.csv` are fine, but the file is not complete. Run it again with more time or more `--threads`; a stricter `--cutoff` (for example 0.7) also leaves fewer reads to measure.

**A whole-genome run with `--plot`.** `--plot` writes one picture for every telomere read. On a large dataset leave it off, and plot single reads with `--read_check` (step 5).

**`Output file ... already exists and is not empty`.** Topsicle does not overwrite an earlier result. Use a new output folder, or add `--override`.

**A warning about the recommended cutoff.** The suggestion comes from a curve fitted to telomere length against TRC, and it is not reliable when the reads do not show a levelling-off (step 4). Use the median for the cutoff you chose.

**You need the numbers of Topsicle 1.1.0.** Add `--legacy`. See [Versions and reproducing published results](../README.md#4-versions-and-reproducing-published-results).
