# E. coli Variant Calling — REL7179B vs ancestral REL606

[![CI](https://github.com/MuhammadTahaSultan020/-Ecoli-variant-calling/actions/workflows/ci.yml/badge.svg)](https://github.com/MuhammadTahaSultan020/-Ecoli-variant-calling/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

**Author:** Muhammad Taha Sultan — BS Bioinformatics, Quaid-i-Azam University, Islamabad
[Website](https://muhammadtahasultan020.github.io) · [GitHub profile](https://github.com/MuhammadTahaSultan020) · [ORCID](https://orcid.org/0009-0004-8849-6334)

End-to-end variant calling on a real evolved *E. coli* clone: raw reads →
FastQC → fastp trimming → BWA-MEM alignment → haploid bcftools calling →
QUAL/depth filtering → gene-overlap annotation. Every number below comes
from the evidence files committed in `results/` and can be regenerated with
one script.

## Data

| Item | Detail |
|---|---|
| Sample | Clone **REL7179B**, generation 15,000 of the Lenski long-term evolution experiment (LTEE) |
| Reads | SRA/ENA run **SRR2584863**, Illumina HiSeq 2500, paired-end 2×150 bp, 1,553,259 read pairs |
| Reference | Its ancestor, *E. coli* B str. **REL606**, NC_012967.1 (RefSeq GCF_000017985.1 / ASM1798v1, 4,629,812 bp) |

Calling an evolved clone against its own ancestor is what makes the variant
list interpretable as mutations accumulated during the experiment.

## Results (verified rerun, December 2026)

| Step | Result | Evidence |
|---|---|---|
| Raw reads | 3,106,518 reads, 465,977,700 bases, Q30 81.6% | `results/trimmed/fastp_report.json` |
| After fastp (defaults) | 2,602,652 reads kept (1,301,326 pairs, 83.8%), Q30 89.1%, mean length 142 bp; 319,910 reads adapter-trimmed | `results/trimmed/fastp_report.json` |
| Alignment (BWA-MEM) | 99.996% of primary reads mapped (2,602,557 / 2,602,652; flagstat rounds to 100.00%), 98.28% properly paired | `results/aligned/SRR2584863.flagstat.txt` |
| Coverage | 99.85% of the chromosome covered, mean depth 80.2×, mean MAPQ 58.6 | `results/aligned/SRR2584863.coverage.txt` |
| Raw haploid calls | **30 records** (24 SNPs, 6 indels) | `results/variants/SRR2584863.raw.vcf.gz`, `.raw.stats.txt` |
| Filtered (QUAL ≥ 30, depth ≥ 10) | **27 records** (21 SNPs, 6 indels) | `results/variants/SRR2584863.filtered.vcf.gz`, `.filtered.stats.txt` |

The 3 records removed by filtering were all low-depth (depth 1, 3 and 6),
exactly the class of call the depth threshold exists to exclude.

![Filtered variant positions along the REL606 chromosome](results/figures/variant_positions.svg)

### Reading the variant list

`results/variants/variant_annotation.tsv` lists every filtered variant with
its allele fraction (from FORMAT/AD) and overlapping REL606 gene:

- 21 of 27 variants fall inside genes, 6 are intergenic. Named genes hit
  include *satP*, *ybaL*, *mrdB*, *topA*, *pykF*, *rplS*, *fis*, *rpsG*,
  *malT*, *mdtD*, *hslU*, *iclR*, *tamB* and *nadR*; the rest are
  hypothetical-protein loci (ECB_RS tags in the table).
- 22 of 27 variants have allele fraction ≥ 0.94, consistent with fixed
  mutations in a haploid clone. Five sit at intermediate fractions
  (0.54–0.77), including a repeat-region expansion at 2,103,887 — these are
  flagged in the table rather than silently trusted: intermediate fractions
  in a clonal haploid sample usually mean a duplicated/repetitive region or
  a mixed subpopulation, and short-read pileup calling alone cannot resolve
  which.
- SNP transition/transversion counts are 5/16 (from `bcftools stats`).

## The mistake this rerun fixes

The first version of this project aligned REL7179B to *E. coli* **K-12
MG1655** and reported **34,384 unfiltered variants**. That number was real
output but wrong biology: REL7179B is an *E. coli* **B** lineage, so almost
all of those differences were B-vs-K-12 strain divergence, not LTEE
mutations. The rerun against the correct ancestor, REL606, gives 27 filtered
variants — three orders of magnitude fewer, and the right order of magnitude
for ~15,000 generations of evolution. The old uncompressed cross-strain VCF
and redundant FastQC ZIPs were removed from the repository head (they remain
in git history); the current VCFs are bgzipped and indexed.

A second, earlier bug is still worth knowing: bcftools defaults to diploid
calling. *E. coli* is haploid, so the pipeline passes `--ploidy 1`
explicitly.

## How to run

```bash
conda env create -f environment.yml
conda activate variant-calling
bash scripts/run_pipeline.sh
```

The script downloads the REL606 reference (NCBI) and the SRR2584863 reads
(ENA, MD5-verified against the checksums ENA publishes), then runs FastQC,
fastp, BWA-MEM, samtools flagstat/coverage, haploid bcftools calling,
QUAL ≥ 30 / depth ≥ 10 filtering, `bcftools stats`, the figure, and
gene-overlap annotation. It refuses to proceed if the reference header is
not NC_012967.1 or a read file fails its MD5 check.

Smoke tests (filter behaviour, figure generator, script syntax) run in
seconds and in CI:

```bash
bash tests/test_smoke.sh   # needs bcftools + Python 3
```

## Tools (pinned in `environment.yml`)

| Tool | Version |
|---|---|
| BWA | 0.7.19 |
| samtools | 1.25 |
| bcftools | 1.25 |
| FastQC | 0.13.0 |
| fastp | 1.4.0 |

These are the exact versions used for the verified rerun. Reads are fetched
directly from ENA, so sra-tools is no longer needed.

## Repository structure

```text
scripts/run_pipeline.sh        End-to-end pipeline (download → annotate)
scripts/plot_variants.py       Variant-position figure (stdlib only)
scripts/annotate_variants.py   Gene-overlap annotation from the RefSeq GFF
environment.yml                Pinned conda environment
tests/                         Smoke tests + fixture VCF (also run in CI)
results/fastqc/                FastQC HTML reports (raw reads)
results/trimmed/               fastp HTML/JSON reports
results/aligned/               flagstat + coverage evidence (BAM not committed)
results/variants/              Raw + filtered VCF.gz (+ index), bcftools
                               stats, variant_annotation.tsv
results/figures/               variant_positions.svg
```

## Limitations

- bcftools pileup calling detects SNPs and small indels only — no structural
  variants, large deletions, or IS-element insertions, all of which occur in
  LTEE clones. A complete mutation list would need a dedicated bacterial
  caller (e.g. breseq) and SV analysis.
- No duplicate marking was performed; at 80× mean depth this mainly affects
  depth-based confidence, not the fixed-variant calls.
- Annotation is gene overlap only, not consequence prediction
  (synonymous/non-synonymous effects are not called).
- One clone, one time point: nothing here estimates mutation rates or
  parallelism across LTEE populations.

## Data sources

- Reference: *E. coli* B str. REL606, NC_012967.1, RefSeq assembly
  GCF_000017985.1 (NCBI FTP).
- Reads: ENA run SRR2584863 (sample alias REL7179B), FASTQ MD5s
  `4a1529a4165970302d6d8cb50b6e7a43` (R1) and
  `33492a66dcc95c3f8fc847b41d2c8ceb` (R2), verified on download.

---

Part of the bioinformatics portfolio of **Muhammad Taha Sultan** (BS
Bioinformatics, Quaid-i-Azam University, Islamabad). More projects:
[https://muhammadtahasultan020.github.io](https://muhammadtahasultan020.github.io) ·
[github.com/MuhammadTahaSultan020](https://github.com/MuhammadTahaSultan020)
