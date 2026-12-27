#!/usr/bin/env bash
# E. coli variant-calling pipeline: REL7179B (Lenski LTEE, generation 15,000)
# called against its ancestor, E. coli B REL606.
#
# Reads:     SRR2584863 (ENA FASTQ, MD5-verified below)
# Reference: E. coli B str. REL606, NC_012967.1
#            (RefSeq assembly GCF_000017985.1 / ASM1798v1, 4,629,812 bp)
#
# An earlier version of this project aligned these reads to E. coli K-12
# MG1655 and reported 34,384 unfiltered records. Most of those were B-vs-K-12
# strain divergence, not LTEE mutations; that result is superseded by this
# REL606 rerun (see README).
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

SAMPLE="SRR2584863"
THREADS="${THREADS:-4}"
REF="reference/REL606.fasta"
REF_URL="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/017/985/GCF_000017985.1_ASM1798v1/GCF_000017985.1_ASM1798v1_genomic.fna.gz"
READS_BASE="https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR258/003/SRR2584863"
# MD5s published by ENA for SRR2584863
MD5_R1="4a1529a4165970302d6d8cb50b6e7a43"
MD5_R2="33492a66dcc95c3f8fc847b41d2c8ceb"

mkdir -p reference data results/fastqc results/trimmed results/aligned \
         results/variants results/figures

check_md5() {
    local actual
    actual="$(md5sum "$1" | awk '{print $1}')"
    if [ "$actual" != "$2" ]; then
        echo "ERROR: MD5 mismatch for $1 (got $actual, expected $2)" >&2
        exit 1
    fi
}

echo "=== Step 1: Reference genome (REL606, NC_012967.1) ==="
if [ ! -f "$REF" ]; then
    curl -fL --retry 3 -o reference/REL606.fasta.gz "$REF_URL"
    gunzip -f reference/REL606.fasta.gz
fi
grep -q '^>NC_012967.1' "$REF" || { echo "ERROR: $REF is not NC_012967.1" >&2; exit 1; }
[ -f "$REF.bwt" ] || bwa index "$REF"
[ -f "$REF.fai" ] || samtools faidx "$REF"

echo "=== Step 2: Sequencing reads ($SAMPLE from ENA) ==="
for mate in 1 2; do
    f="data/${SAMPLE}_${mate}.fastq.gz"
    [ -f "$f" ] || curl -fL --retry 3 -C - -o "$f" "$READS_BASE/${SAMPLE}_${mate}.fastq.gz"
done
check_md5 "data/${SAMPLE}_1.fastq.gz" "$MD5_R1"
check_md5 "data/${SAMPLE}_2.fastq.gz" "$MD5_R2"

echo "=== Step 3: Quality control (FastQC) ==="
fastqc -t "$THREADS" --outdir results/fastqc \
    "data/${SAMPLE}_1.fastq.gz" "data/${SAMPLE}_2.fastq.gz"
# FastQC ZIPs duplicate the HTML reports; keep only the HTML in the repo.
rm -f results/fastqc/*.zip

echo "=== Step 4: Trimming (fastp, default settings) ==="
fastp -w "$THREADS" \
  -i "data/${SAMPLE}_1.fastq.gz" -I "data/${SAMPLE}_2.fastq.gz" \
  -o "results/trimmed/${SAMPLE}_1.trimmed.fastq.gz" \
  -O "results/trimmed/${SAMPLE}_2.trimmed.fastq.gz" \
  --html results/trimmed/fastp_report.html \
  --json results/trimmed/fastp_report.json

echo "=== Step 5: Alignment (BWA-MEM) + sort ==="
bwa mem -t "$THREADS" "$REF" \
  "results/trimmed/${SAMPLE}_1.trimmed.fastq.gz" \
  "results/trimmed/${SAMPLE}_2.trimmed.fastq.gz" \
  | samtools sort -@ "$THREADS" -o "results/aligned/${SAMPLE}.sorted.bam" -
samtools index "results/aligned/${SAMPLE}.sorted.bam"
samtools flagstat "results/aligned/${SAMPLE}.sorted.bam" \
  | tee "results/aligned/${SAMPLE}.flagstat.txt"
samtools coverage "results/aligned/${SAMPLE}.sorted.bam" \
  | tee "results/aligned/${SAMPLE}.coverage.txt"

echo "=== Step 6: Haploid variant calling (bcftools, --ploidy 1) ==="
# E. coli is haploid; bcftools defaults to diploid, hence --ploidy 1.
bcftools mpileup -f "$REF" -a FORMAT/AD,FORMAT/DP \
    "results/aligned/${SAMPLE}.sorted.bam" \
  | bcftools call -mv --ploidy 1 -Oz -o "results/variants/${SAMPLE}.raw.vcf.gz"
bcftools index "results/variants/${SAMPLE}.raw.vcf.gz"

echo "=== Step 7: Filtering (QUAL >= 30 and depth >= 10) ==="
bcftools filter -i 'QUAL>=30 && INFO/DP>=10' -Oz \
  -o "results/variants/${SAMPLE}.filtered.vcf.gz" \
  "results/variants/${SAMPLE}.raw.vcf.gz"
bcftools index "results/variants/${SAMPLE}.filtered.vcf.gz"

echo "=== Step 8: Evidence (bcftools stats) + figure ==="
bcftools stats "results/variants/${SAMPLE}.raw.vcf.gz" \
  > "results/variants/${SAMPLE}.raw.stats.txt"
bcftools stats "results/variants/${SAMPLE}.filtered.vcf.gz" \
  > "results/variants/${SAMPLE}.filtered.stats.txt"
python3 scripts/plot_variants.py \
  "results/variants/${SAMPLE}.filtered.vcf.gz" \
  results/figures/variant_positions.svg

echo "=== Step 9: Gene-overlap annotation (RefSeq GFF) ==="
if [ ! -f reference/REL606.gff ]; then
    curl -fL --retry 3 -o reference/REL606.gff.gz \
      "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/017/985/GCF_000017985.1_ASM1798v1/GCF_000017985.1_ASM1798v1_genomic.gff.gz"
    gunzip -f reference/REL606.gff.gz
fi
python3 scripts/annotate_variants.py \
  "results/variants/${SAMPLE}.filtered.vcf.gz" \
  reference/REL606.gff \
  results/variants/variant_annotation.tsv

echo "=== Pipeline complete ==="
echo "Raw variant records:      $(bcftools view -H "results/variants/${SAMPLE}.raw.vcf.gz" | wc -l)"
echo "Filtered variant records: $(bcftools view -H "results/variants/${SAMPLE}.filtered.vcf.gz" | wc -l)"
