# E. coli Variant Calling

**Author:** Muhammad Taha Sultan — BS Bioinformatics, Quaid-i-Azam University, Islamabad  
[Website](https://muhammadtahasultan020.github.io) · [GitHub profile](https://github.com/MuhammadTahaSultan020)


This is a small variant-calling project I built to actually practice the full workflow — from raw sequencing reads all the way to a real list of genetic variants — instead of just reading about how it's done.

I used *E. coli* (specifically the K-12 MG1655 reference strain) because it's small enough to run on a normal laptop, fully public, and it's what most beginner variant-calling tutorials use for exactly that reason.

## What I actually did

1. **Got a reference genome** — downloaded the real *E. coli* K-12 genome from NCBI (accession NC_000913.3, about 4.6 million base pairs) and indexed it so alignment tools can search it quickly.

2. **Got real sequencing data** — downloaded a real, publicly available sequencing run (SRR2584863) from NCBI's SRA. About 1.5 million paired-end reads, 150bp each.

3. **Checked data quality first** — ran FastQC before trusting the data at all. Most checks passed, but there was a real adapter contamination warning, so I didn't skip past it.

4. **Trimmed the reads** — used fastp to remove adapter contamination and low-quality bases. Lost about 16% of reads in the process, but the remaining reads were noticeably higher quality (Q30 went from ~74% to ~85% on one of the read files).

5. **Aligned to the reference** — used BWA to map the trimmed reads onto the E. coli genome. About 94% of reads mapped successfully, which is a solid result.

6. **Called variants** — used bcftools to actually find the positions where this sample's DNA differs from the reference genome.

## A mistake I made and fixed

The first time I ran variant calling, I didn't notice that bcftools defaults to assuming a *diploid* organism (two copies of the genome, like humans have). E. coli is haploid — it only has one copy. I caught this from a warning message in the tool's own output, and re-ran it with `--ploidy 1` set correctly. Small thing, but it's the difference between actually understanding what a tool is doing versus just running a command and hoping for the best.

## Result

**34,384 unfiltered variant records** called against *E. coli* K-12 MG1655 (NC_000913.3): 34,109 SNPs and 275 indel/other records. Important context: SRR2584863 is clone REL7179B from generation 15,000 of the Lenski long-term evolution experiment, an *E. coli* B lineage whose ancestor is REL606 — so most of these differences represent divergence between the B and K-12 strains, not mutations accumulated during the experiment. No QUAL/depth filter was applied (302 records have QUAL < 30; 644 have depth < 10). Rerunning against REL606 is the planned correction.

## How to run it

```bash
conda env create -f environment.yml
conda activate variant-calling
cd scripts
./run_pipeline.sh
```

## Tools used

samtools, bwa, bcftools, fastqc, fastp, sra-tools — all installed via Conda/Bioconda.

## Repository structure

```text
scripts/run_pipeline.sh   End-to-end pipeline script
environment.yml           Conda environment (BWA, bcftools, FastQC, fastp, samtools, sra-tools)
results/fastqc/           FastQC reports for the raw reads
results/trimmed/          fastp trimming reports
results/variants/         Final variant calls (SRR2584863.vcf)
```

## Data sources

- Reference genome: *E. coli* K-12 MG1655, NCBI accession NC_000913.3
- Sequencing reads: NCBI SRA run SRR2584863, clone REL7179B, Lenski long-term evolution experiment generation 15,000 (paired-end, 1,553,259 read pairs, 150 bp); ancestral strain *E. coli* B REL606

## Why I built this

I'm a bioinformatics undergrad building toward research and computational biology work, and I wanted a real, complete example of this workflow under my belt — not just theoretical knowledge of what alignment or variant calling *is*, but actually having done it, hit a real mistake, and fixed it properly.

---

Part of the bioinformatics portfolio of **Muhammad Taha Sultan** (BS Bioinformatics, Quaid-i-Azam University, Islamabad). More projects: [https://muhammadtahasultan020.github.io](https://muhammadtahasultan020.github.io) · [github.com/MuhammadTahaSultan020](https://github.com/MuhammadTahaSultan020)
