#!/bin/bash
# E. coli variant-calling pipeline
# Requires the 'variant-calling' conda environment to be active

set -e  # exit immediately if any command fails

REF="../reference/ecoli_reference.fasta"
SAMPLE="SRR2584863"
THREADS=4

mkdir -p ../reference ../data ../results/fastqc ../results/trimmed ../results/aligned ../results/variants

echo "=== Step 1: Downloading reference genome ==="
cd ../reference
if [ ! -f ecoli_reference.fasta ]; then
    curl -o ecoli_reference.fasta.gz "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz"
    gunzip ecoli_reference.fasta.gz
    bwa index ecoli_reference.fasta
    samtools faidx ecoli_reference.fasta
fi
cd ../scripts

echo "=== Step 2: Downloading sequencing reads ==="
cd ../data
if [ ! -f "${SAMPLE}_1.fastq" ]; then
    prefetch $SAMPLE
    fasterq-dump $SAMPLE --outdir .
fi
cd ../scripts

echo "=== Step 3: Quality control ==="
mkdir -p ../results/fastqc
fastqc ../data/${SAMPLE}_1.fastq ../data/${SAMPLE}_2.fastq -o ../results/fastqc

echo "=== Step 4: Trimming ==="
mkdir -p ../results/trimmed
fastp \
  -i ../data/${SAMPLE}_1.fastq -I ../data/${SAMPLE}_2.fastq \
  -o ../results/trimmed/${SAMPLE}_1.trimmed.fastq \
  -O ../results/trimmed/${SAMPLE}_2.trimmed.fastq \
  --html ../results/trimmed/fastp_report.html \
  --json ../results/trimmed/fastp_report.json

echo "=== Step 5: Alignment ==="
mkdir -p ../results/aligned
bwa mem -t $THREADS $REF \
  ../results/trimmed/${SAMPLE}_1.trimmed.fastq \
  ../results/trimmed/${SAMPLE}_2.trimmed.fastq \
  > ../results/aligned/${SAMPLE}.sam

echo "=== Step 6: Sort and index alignment ==="
samtools sort -@ $THREADS -o ../results/aligned/${SAMPLE}.sorted.bam ../results/aligned/${SAMPLE}.sam
samtools index ../results/aligned/${SAMPLE}.sorted.bam
samtools flagstat ../results/aligned/${SAMPLE}.sorted.bam | tee ../results/aligned/${SAMPLE}.flagstat.txt

echo "=== Step 7: Variant calling ==="
mkdir -p ../results/variants
bcftools mpileup -f $REF ../results/aligned/${SAMPLE}.sorted.bam | \
  bcftools call -mv --ploidy 1 -Ov -o ../results/variants/${SAMPLE}.vcf

echo "=== Pipeline complete ==="
echo "Total variants called: $(grep -vc '^#' ../results/variants/${SAMPLE}.vcf)"
