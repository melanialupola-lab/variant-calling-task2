#!/bin/bash
# Part 1 pipeline: run in the varcall conda environment
DATA=/home/jovyan/shared-team/SL50188A/task2/data

# 1. Mutate both genomes (300 SNPs + 20 indels each)
python3 mutate.py $DATA/EcoliK12-MG1655.fasta Ecoli_mut.fasta Ecoli_truth.vcf
python3 mutate.py $DATA/NC_037282.1.fasta NC_mut.fasta NC_truth.vcf

# 2. Test the mutator
python3 test_mutate.py $DATA/EcoliK12-MG1655.fasta Ecoli_mut.fasta Ecoli_truth.vcf
python3 test_mutate.py $DATA/NC_037282.1.fasta NC_mut.fasta NC_truth.vcf

# 3. Simulate perfect 100bp reads at 30x
python3 simulate_reads.py Ecoli_mut.fasta Ecoli_reads.fastq
python3 simulate_reads.py NC_mut.fasta NC_reads.fastq

# 4. Map to the ORIGINAL reference and call variants
for G in Ecoli:EcoliK12-MG1655 NC:NC_037282.1; do
  P=${G%%:*}; REF=$DATA/${G##*:}.fasta
  minimap2 -ax sr $REF ${P}_reads.fastq > $P.sam
  samtools sort -o $P.bam $P.sam
  samtools index $P.bam
  bcftools mpileup -Ou -f $REF $P.bam | bcftools call -vc -Ov -o ${P}_calls.vcf
done

# 5. Normalise indels
bcftools norm -f $DATA/EcoliK12-MG1655.fasta Ecoli_truth.vcf -Ov -o Ecoli_truth.norm.vcf
bcftools norm -f $DATA/EcoliK12-MG1655.fasta Ecoli_calls.vcf -Ov -o Ecoli_calls.norm.vcf
bcftools norm -f $DATA/NC_037282.1.fasta NC_truth.vcf -Ov -o NC_truth.norm.vcf
bcftools norm -f $DATA/NC_037282.1.fasta NC_calls.vcf -Ov -o NC_calls.norm.vcf

# 6. Precision and recall (before and after normalising)
python3 evaluate.py Ecoli_truth.vcf Ecoli_calls.vcf
python3 evaluate.py NC_truth.vcf NC_calls.vcf
python3 evaluate.py Ecoli_truth.norm.vcf Ecoli_calls.norm.vcf
python3 evaluate.py NC_truth.norm.vcf NC_calls.norm.vcf