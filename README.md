# Part 1: Benchmarking a variant caller (minimap2 + bcftools) with simulated mutations

## Aim
To measure how accurately a standard variant-calling pipeline (minimap2 mapping, bcftools mpileup/call) finds variants when the true answer is known. I planted 300 SNPs and 20 small indels in two genomes, simulated perfect reads from the mutated genomes, mapped them to the original genomes, called variants, and compared the calls to the planted truth.

## Genomes used
| Genome | Sequence name | Length (bp) | Mutated length (bp) |
|---|---|---|---|
| *E. coli* K-12 MG1655 (`EcoliK12-MG1655.fasta`) | NC_000913.3 | 4,641,652 | 4,641,618 (-34) |
| *P. falciparum* 3D7 chromosome 11 (`NC_037282.1.fasta`) | NC_037282.1 | 2,038,340 | 2,038,339 (-1) |

NC_037282.1 is the *Plasmodium falciparum* 3D7 genome assembly, chromosome 11 ([NCBI record](https://www.ncbi.nlm.nih.gov/nuccore/NC_037282.1/)). Each file contains a single sequence, so there were no plasmids to handle.

## Files in this repository
| File | Purpose |
|---|---|
| `mutate.py` | Adds 300 SNPs + 20 indels to a genome; writes the mutated FASTA and a truth VCF |
| `test_mutate.py` | Seven automated checks on the mutator's output |
| `simulate_reads.py` | Makes error-free 100 bp reads at 30x coverage |
| `evaluate.py` | Counts TP/FP/FN and calculates precision and recall |
| `run_pipeline.sh` | Record of every command, in order (a record, not meant to be re-run) |

Large outputs (mutated genomes, reads, BAM and VCF files) are not in GitHub. They are on CLIMB in `/home/jovyan/task2`.

## Methods

### 1. Mutation script (`mutate.py`)
- Picks 320 random positions in the genome and makes 300 of them SNPs and 20 of them indels, in random order.
- **SNPs:** the base is changed to a different base (A, C, G or T), chosen at random.
- **Indels:** random length 1-10 bp, 50% deletion and 50% insertion. Inserted bases are random. Indels use the VCF anchor-base convention (e.g. deleting `GTA` after `C` is REF=`CGTA`, ALT=`C`).
- **Spacing:** every mutation is at least 50 bp from every other, and at least 100 bp from the ends of the sequence, so that no two mutations overlap.
- **Clean sequence only:** positions are skipped if the nearby bases include anything other than A, C, G or T.
- **Coordinates:** mutations are applied from the end of the genome to the start, so an indel never shifts the position of a mutation that has not yet been applied. The truth VCF uses the coordinates of the **original** reference, because the reads are later mapped to the original.
- **Reproducibility:** random seed 42.
- For *E. coli* the random draw produced 12 deletions and 8 insertions.

### 2. Read simulation (`simulate_reads.py`)
- Number of reads = genome length x 30 / 100: 1,392,485 reads for *E. coli* and 611,501 for NC_037282.1.
- Each read is 100 bp from a random start position on the mutated genome. About half are reverse-complemented, to mimic reads from both strands.
- Reads are perfect (no sequencing errors). Every base has the same quality character, `I`. Random seed 1.

### 3. Mapping and variant calling
All reads were mapped to the **original, unmutated** reference, so the differences between reads and reference are exactly the planted mutations.

    minimap2 -ax sr REF.fasta reads.fastq > sample.sam      (minimap2 2.31-r1302)
    samtools sort -o sample.bam sample.sam
    samtools index sample.bam
    bcftools mpileup -Ou -f REF.fasta sample.bam | bcftools call -vc -Ov -o sample_calls.vcf

The `bcftools mpileup | bcftools call -vc` form is the one used in the class example. bcftools called 315 variants for *E. coli* and 320 for NC_037282.1.

### 4. Comparison with the truth (`evaluate.py`)
A call counts as correct (TP) only if position, REF and ALT all match a truth variant exactly. Calls with no match are false positives (FP), and truth variants with no matching call are false negatives (FN).

- Precision = TP / (TP + FP)
- Recall = TP / (TP + FN)

SNPs (REF and ALT both 1 base) and indels were scored separately.

Indels can be written in more than one equivalent way, so the comparison was run twice: once on the raw VCFs, and once after rewriting both the truth and call VCFs in a standard left-aligned form with `bcftools norm -f REF.fasta`. `bcftools norm` needed the `TYPE` field declared in the truth VCF header, so `mutate.py` writes an `##INFO` line for it.

## How I tested the mutator
`test_mutate.py` takes the original genome, the mutated genome and the truth VCF, and runs seven checks. All seven passed for both genomes.

1. There are exactly 300 SNPs and 20 indels.
2. Every SNP changes the base (REF is not the same as ALT).
3. Every indel is 1-10 bp long and starts with its anchor base.
4. Every REF allele in the truth file matches the original genome at that position.
5. Mutated length = original length + inserted bases - deleted bases (-34 for *E. coli*, -1 for NC_037282.1, which matches the measured lengths).
6. Walking through the truth file left to right with a running offset, every ALT allele is found at the expected place in the mutated genome. This checks the output in a different way from how `mutate.py` built it (right to left), so a bug in one method would show up as a disagreement.
7. All mutations are at least 50 bp apart.

I also ran the program step by step while building it (read the genome, SNPs only, indels, then writing files) and looked at the output by eye at each stage.

## Results

### After `bcftools norm` (main result)
| Genome | Type | TP | FP | FN | Precision | Recall |
|---|---|---|---|---|---|---|
| *E. coli* K-12 | SNPs | 296 | 0 | 4 | 1.000 | 0.987 |
| *E. coli* K-12 | Indels | 19 | 0 | 1 | 1.000 | 0.950 |
| NC_037282.1 | SNPs | 300 | 0 | 0 | 1.000 | 1.000 |
| NC_037282.1 | Indels | 20 | 0 | 0 | 1.000 | 1.000 |

### Before `bcftools norm` (exact string match)
| Genome | Type | TP | FP | FN | Precision | Recall |
|---|---|---|---|---|---|---|
| *E. coli* K-12 | SNPs | 296 | 0 | 4 | 1.000 | 0.987 |
| *E. coli* K-12 | Indels | 7 | 12 | 13 | 0.368 | 0.350 |
| NC_037282.1 | SNPs | 300 | 0 | 0 | 1.000 | 1.000 |
| NC_037282.1 | Indels | 13 | 7 | 7 | 0.650 | 0.650 |

`bcftools norm` realigned 9 truth and 12 called indels in *E. coli*, and 6 truth and 7 called indels in NC_037282.1. Raw score files are `results_*_raw.txt` and `results_*_normalised.txt` in `/home/jovyan/task2`.

## Discussion

**The SNP caller (the question asked).** Precision was 1.0 for both genomes: every SNP reported was a planted one, with no false positives. Recall was 1.0 for NC_037282.1 and 0.987 for *E. coli* (296 of 300 SNPs found).

**Why the raw indel scores were low.** Before normalising, every missed indel (FN) was paired with a false positive (FP): 13 FN and 12 FP in *E. coli*, 7 FN and 7 FP in NC_037282.1. Comparing the truth and call VCFs by eye showed the same indels written differently. For example, I planted `TTT -> T` at position 2652387, but bcftools reported `ATTTT -> ATT` at 2652386. Both delete two T's from the same run of T's. When an indel sits in a repeated stretch of sequence, the same change can be written at several positions, so an exact match counts it as one miss plus one false alarm. After `bcftools norm` rewrote both files in a standard form, all false positives disappeared, and indel precision rose to 1.0.

**Why recall is below 1.0 in *E. coli*.** Four SNPs and one indel were not called. I did not investigate these individually. Possible reasons are chance low coverage at that position, a variant close to another variant, or ambiguous mapping in a repeat.

**Limitations.**
- The reads had no sequencing errors, so these scores are best-case. Real data would give lower precision and recall.
- Mutations were kept at least 50 bp apart. Clustered variants, which are harder to call, were not tested.
- I used one random seed, so these numbers come from a single simulated run. A different seed could miss different variants.
- bcftools assumed diploid samples, and the calls came out as `1/1` (homozygous alternate). This is expected because every planted mutation is present in every read.



# Part 2: Variant calling pipeline

## What the pipeline does

`pipeline.sh` takes a reference FASTA and either one (single-end) or two (paired-end) Illumina read files, and runs:

1. Mapping with minimap2 (`-ax sr`), then samtools sort and index
2. Variant calling with bcftools (`mpileup | call -vc`), then `bcftools norm`
3. Variant calling with snippy (which uses bwa and freebayes), then `bcftools norm`
4. `combine_vcfs.py`, which merges the two VCFs into one and gives every record a trust score

Usage: `bash pipeline.sh ref.fasta output_name reads_1.fastq [reads_2.fastq]`
It must be run in the conda environment that contains snippy, minimap2, samtools and bcftools.

## Combining and the trust score

The two VCFs are merged as a union, keyed on (chromosome, position, REF, ALT). Snippy sometimes writes neighbouring SNPs as one multi-base change, while bcftools writes them separately, so multi-base changes of equal length are split into single SNPs before comparing.

Each record gets a `TRUST` score from 0 to 1: 0.4 x (callers that found it / 2) + 0.2 x min(1, QUAL/200) + 0.2 x (fraction of reads supporting it) + 0.2 x min(1, mapping quality/60). The weights are my own choice and have not been calibrated against anything. If a value is missing, a neutral default is used.

## Results on simulated data (E. coli K-12, 320 planted variants, 30x single-end reads)

| Caller | TP | FP | FN | Precision | Recall (all) | Recall SNPs | Recall indels |
|---|---|---|---|---|---|---|---|
| bcftools | 315 | 0 | 5 | 1.000 | 0.984 | 0.987 | 0.95 |
| snippy | 312 | 0 | 8 | 1.000 | 0.975 | 0.977 | 0.95 |
| combined | 315 | 0 | 5 | 1.000 | 0.984 | 0.987 | 0.95 |

Both VCFs were normalised with `bcftools norm` before scoring, because the same indel can be written in different ways. Without this, snippy's raw output scored 9 false positives only because of how indels were written.

**Is the combined VCF better than either caller alone?** Better than snippy, but not better than bcftools. Every one of snippy's 312 calls was also found by bcftools, so the union is identical to bcftools. Neither caller made a false positive, so there was nothing for combining to fix. This simulated data therefore cannot show whether the trust score helps.

**The 5 missed variants** were missed by both callers. I checked one of them (position 3,425,949): all 27 reads covering it have mapping quality 0, meaning the mapper could not place them uniquely. The other four are in the same kinds of regions (three lie within 1.4 kb of each other) but I did not check each one. This looks like a repeated region, probably a ribosomal RNA operon (from my knowledge of the E. coli genome, not checked here). Short reads cannot be placed uniquely there, so a variant is missed.

## Results on real data (SRR25083113, paired-end, against the K-12 reference)

| | Variants |
|---|---|
| bcftools | 69,924 |
| snippy | 67,377 |
| found by both | 66,332 |
| bcftools only | 3,592 |
| snippy only | 1,045 |
| combined (union) | 70,969 |

Trust scores: 66,353 high (0.8 or above), 4,162 medium (0.5 to 0.8), 454 low (under 0.5).

There is no truth set for this data, so I cannot calculate precision or recall. The large number of variants is expected if the sample is a different strain from K-12, but I have not confirmed which strain it is. Snippy also marked 2,874 sites as heterozygous, which is unusual for a bacterium and I did not investigate it.

**A problem I found and fixed:** at first only 47,350 variants were shared, and 8,239 of the 8,561 snippy-only calls were multi-base changes. This was a representation difference, not a real disagreement. After splitting multi-base changes into SNPs, the shared count rose to 66,332.

## Does `samtools tview` support the scores?

I checked two variants, so this is a small sample.

- Position 58 (G>C), trust 0.993, found by both callers: all 18 reads covering it show C, on both the forward and reverse strands.
- Position 2,818,284 (C>T), trust 0.415, found by bcftools only (QUAL about 3): only about 19% of the 23 reads show T, and they appear to be on the reverse strand only.

In both cases the read evidence agrees with the score. Two variants cannot show that the score is reliable in general.

## Limitations

- The trust score weights are not calibrated, and the simulated data has no false positives, so it cannot test them.
- The simulated reads are perfect (no sequencing errors), so they are easier than real data.
- Variants in repeated regions are missed by both callers.
- Two callers that both use mapping can share the same mistakes, so agreement is not proof that a variant is real.


## AI statement

**AI used:** Claude 

**How I used it:** I used Claude as support. Claude assisted with generating the initial versions of mutate.py, test_mutate.py, simulate_reads.py and evaluate.py, which I then implemented and ran in the CLIMB environment. I referred to the example commands provided in class (the snps folder) to check the suggested mapping, variant-calling and bcftools norm commands. I worked through each stage of the pipeline, checking the terminal outputs and using Claude to support troubleshooting when errors occurred. This included resolving an indentation error and correcting a missing VCF header line that prevented bcftools norm from running successfully.

**What I did myself:** I set up the working folder and environment, ran every command and script, checked the output at each step (for example the 320 variants and the mutated genome lengths), looked up the organism for NC_037282.1 on NCBI, and ran the analysis.