#!/usr/bin/env python3
"""Annotate filtered variants with overlapping REL606 genes (stdlib only).

Usage:
    python3 scripts/annotate_variants.py <variants.vcf.gz> <annotation.gff[.gz]> <out.tsv>

Overlap is reported at gene level (gene/pseudogene/rRNA/tRNA features from
the RefSeq GFF for GCF_000017985.1); this is not a consequence predictor —
it does not call synonymous/non-synonymous effects. Allele fraction is
computed from FORMAT/AD as alt/(ref+alt).
"""
import gzip
import sys
from urllib.parse import unquote


def open_maybe_gz(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def parse_gff(path):
    features = []
    with open_maybe_gz(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("gene", "pseudogene", "rRNA", "tRNA", "ncRNA"):
                continue
            attrs = dict(
                kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            name = unquote(attrs.get("gene", attrs.get("Name", ".")))
            locus = attrs.get("locus_tag", attrs.get("old_locus_tag", "."))
            features.append((int(f[3]), int(f[4]), f[6], f[2], name, locus))
    return sorted(features)


def parse_vcf(path):
    variants = []
    with open_maybe_gz(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
            fmt = f[8].split(":")
            sample = dict(zip(fmt, f[9].split(":")))
            ad = [int(x) for x in sample.get("AD", "0,0").split(",")]
            af = ad[1] / sum(ad) if len(ad) > 1 and sum(ad) else 0.0
            variants.append({
                "pos": int(f[1]), "ref": f[3], "alt": f[4],
                "qual": float(f[5]), "dp": info.get("DP", "."),
                "ad_ref": ad[0], "ad_alt": ad[1] if len(ad) > 1 else 0,
                "af": af,
            })
    return variants


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    vcf, gff, out = sys.argv[1:4]
    features = parse_gff(gff)
    variants = parse_vcf(vcf)
    with open(out, "w") as fh:
        fh.write("pos\tref\talt\tqual\tdepth\tad_ref\tad_alt\tallele_fraction\t"
                 "overlapping_feature\tgene\tlocus_tag\tstrand\n")
        for v in variants:
            hits = [ft for ft in features if ft[0] <= v["pos"] <= ft[1]]
            if hits:
                _s, _e, strand, ftype, name, locus = hits[0]
            else:
                strand, ftype, name, locus = ".", "intergenic", ".", "."
            fh.write(f"{v['pos']}\t{v['ref']}\t{v['alt']}\t{v['qual']:.1f}\t"
                     f"{v['dp']}\t{v['ad_ref']}\t{v['ad_alt']}\t{v['af']:.3f}\t"
                     f"{ftype}\t{name}\t{locus}\t{strand}\n")
    print(f"Wrote {out}: {len(variants)} variants annotated")


if __name__ == "__main__":
    main()
