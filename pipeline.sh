#!/bin/bash
# Usage: bash pipeline.sh ref.fasta name reads_1.fastq [reads_2.fastq]
# Give one reads file for single-end reads, or two for a pair.
set -e

REF=$1
NAME=$2
R1=$3
R2=$4

if [ -z "$REF" ] || [ -z "$NAME" ] || [ -z "$R1" ]; then
    echo "Usage: bash pipeline.sh ref.fasta name reads_1.fastq [reads_2.fastq]"
    exit 1
fi

mkdir -p $NAME

if [ -z "$R2" ]; then
    MAP_READS="$R1"
    SNIPPY_READS="--se $R1"
else
    MAP_READS="$R1 $R2"
    SNIPPY_READS="--R1 $R1 --R2 $R2"
fi

echo "Step 1: mapping with minimap2"
minimap2 -ax sr $REF $MAP_READS | samtools sort -o $NAME/map.bam
samtools index $NAME/map.bam

echo "Step 2: calling variants with bcftools"
bcftools mpileup -Ou -f $REF $NAME/map.bam | bcftools call -vc -Ov -o $NAME/bcftools.vcf
bcftools norm -f $REF $NAME/bcftools.vcf -Ov -o $NAME/bcftools.norm.vcf

echo "Step 3: calling variants with snippy"
snippy --outdir $NAME/snippy --ref $REF $SNIPPY_READS --cpus 4 --force
bcftools norm -f $REF $NAME/snippy/snps.vcf -Ov -o $NAME/snippy.norm.vcf

echo "Step 4: combining the two VCFs and scoring"
python3 combine_vcfs.py $NAME/bcftools.norm.vcf $NAME/snippy.norm.vcf $NAME/combined.vcf

echo "Done. Final file: $NAME/combined.vcf"