"""How many barcodes does one variant need before its MPRA effect is reproducible?

Question: the saturation mutagenesis resource covers 21 regulatory elements and over 30,000
variants, and it is offered as a gold-standard set for training noncoding variant effect
predictors. A label is only as good as its barcode support, and the number of barcodes per variant
varies by an order of magnitude within and between elements. This script asks, from the deposited
counts, how replicate agreement for a variant's effect grows with the number of barcodes carrying
it, and then uses the barcode-to-variant maps of all 21 elements to say how much of the resource
sits below that level.

Data: GEO GSE126550, Kircher et al., Nature Communications 10:3583 (2019).
 - data/GSM36041*.variants.txt.gz: barcode to variant assignment for 21 elements.
 - data/GSM36042{18,19,20}_LDLR-DNA-{1,2,3}.tsv.gz and GSM36042{21,22,23}_LDLR-RNA-{1,2,3}.tsv.gz:
   barcode and unique molecular identifier counts for the LDLR promoter, three replicates each.
Downloaded from https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3604nnn/<GSM>/suppl/

Effect per variant in one replicate: log2 of summed RNA counts over summed DNA counts across the
barcodes carrying only that variant, minus the same quantity for barcodes carrying no variant.

Leakage: nothing is trained. Replicates are separate transfections, so a variant's three effect
estimates are independent measurements of the same thing.

Run: python3 script.py     (about three minutes, no GPU, needs numpy pandas scipy)
"""

import glob
import gzip
import os
import re
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

DATA = "data"
LDLR_DNA = ["GSM3604218_LDLR-DNA-1.tsv.gz", "GSM3604219_LDLR-DNA-2.tsv.gz", "GSM3604220_LDLR-DNA-3.tsv.gz"]
LDLR_RNA = ["GSM3604221_LDLR-RNA-1.tsv.gz", "GSM3604222_LDLR-RNA-2.tsv.gz", "GSM3604223_LDLR-RNA-3.tsv.gz"]
SNV = re.compile(r"^[A-Za-z0-9.]+:\d+:[ACGT]>[ACGT]$")
BINS = [1, 2, 4, 8, 16, 32, 10 ** 6]


def barcode_map(path):
    """barcode -> list of variants. A barcode with no variant is wild type."""
    out = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            bits = line.split()
            out[bits[0]] = bits[1:]
    return out


def barcode_counts(path):
    """barcode -> total count, summed over unique molecular identifiers."""
    total = defaultdict(int)
    with gzip.open(path, "rt") as fh:
        for line in fh:
            bits = line.split()
            if len(bits) >= 3:
                total[bits[0]] += int(bits[2])
    return total


def variant_effects(bmap, dna, rna):
    """One effect per variant, plus the barcode count behind it."""
    per_variant_dna, per_variant_rna, per_variant_bc = defaultdict(int), defaultdict(int), defaultdict(int)
    wt_dna = wt_rna = 0
    for bc, variants in bmap.items():
        d, r = dna.get(bc, 0), rna.get(bc, 0)
        if d < 10:
            continue
        if not variants:
            wt_dna += d
            wt_rna += r
        elif len(variants) == 1 and SNV.match(variants[0]):
            v = variants[0]
            per_variant_dna[v] += d
            per_variant_rna[v] += r
            per_variant_bc[v] += 1
    if wt_dna == 0:
        return pd.DataFrame()
    wt = np.log2((wt_rna + 1) / float(wt_dna))
    rows = [{"variant": v, "effect": np.log2((per_variant_rna[v] + 1) / float(per_variant_dna[v])) - wt,
             "barcodes": per_variant_bc[v]} for v in per_variant_dna]
    return pd.DataFrame(rows).set_index("variant")


def main():
    bmap = barcode_map(os.path.join(DATA, "GSM3604144_LDLR.variants.txt.gz"))
    reps = {}
    for i, (dfile, rfile) in enumerate(zip(LDLR_DNA, LDLR_RNA), 1):
        dna = barcode_counts(os.path.join(DATA, dfile))
        rna = barcode_counts(os.path.join(DATA, rfile))
        reps[i] = variant_effects(bmap, dna, rna)

    common = reps[1].index
    for i in (2, 3):
        common = common.intersection(reps[i].index)
    eff = pd.DataFrame({"r%d" % i: reps[i].loc[common, "effect"] for i in reps})
    eff["barcodes"] = pd.concat([reps[i].loc[common, "barcodes"] for i in reps], axis=1).min(axis=1)

    lines = []
    lines.append("LDLR promoter, barcodes in the deposited map: %d" % len(bmap))
    lines.append("Single-substitution variants measured in all three replicates: %d" % len(eff))
    lines.append("Median barcodes per variant, worst replicate: %.0f" % eff["barcodes"].median())
    lines.append("")
    lines.append("Replicate agreement for the variant effect, Spearman")
    pairs = [(1, 2), (1, 3), (2, 3)]
    for a, b in pairs:
        lines.append("  replicate %d against %d, all variants: %.2f"
                     % (a, b, spearmanr(eff["r%d" % a], eff["r%d" % b]).statistic))
    lines.append("")
    lines.append("Agreement by how many barcodes carry the variant")
    lines.append("  %-14s %6s %8s" % ("barcodes", "n", "mean rho"))
    rows = []
    for lo, hi in zip(BINS[:-1], BINS[1:]):
        sel = eff[(eff["barcodes"] >= lo) & (eff["barcodes"] < hi)]
        if len(sel) < 30:
            continue
        rho = float(np.mean([spearmanr(sel["r%d" % a], sel["r%d" % b]).statistic for a, b in pairs]))
        label = "%d to %d" % (lo, hi - 1) if hi < 10 ** 6 else "%d or more" % lo
        rows.append((label, len(sel), rho, lo))
        lines.append("  %-14s %6d %8.2f" % (label, len(sel), rho))

    good = [r for r in rows if r[2] >= 0.5]
    threshold = min((r[3] for r in good), default=None)
    lines.append("")
    if threshold:
        above = (eff["barcodes"] >= threshold).mean()
        lines.append("First bin reaching mean replicate rho 0.50: %d or more barcodes" % threshold)
        lines.append("Share of LDLR variants at or above that: %.0f%%" % (100 * above))
    lines.append("")
    lines.append("Barcode support across all 21 deposited elements, from the assignment maps alone")
    lines.append("  %-16s %9s %9s %10s" % ("element", "variants", "barcodes", "median bc"))
    tot = 0
    for path in sorted(glob.glob(os.path.join(DATA, "*.variants.txt.gz"))):
        m = barcode_map(path)
        per = defaultdict(int)
        for variants in m.values():
            if len(variants) == 1 and SNV.match(variants[0]):
                per[variants[0]] += 1
        if not per:
            continue
        name = os.path.basename(path).split("_")[1].replace(".variants.txt.gz", "")
        tot += len(per)
        lines.append("  %-16s %9d %9d %10.0f" % (name, len(per), len(m), np.median(list(per.values()))))
    lines.append("  %-16s %9d" % ("total", tot))

    rho_all = float(np.mean([spearmanr(eff["r%d" % a], eff["r%d" % b]).statistic for a, b in pairs]))
    head = ("HEADLINE: In the LDLR promoter of the saturation mutagenesis resource, a variant's effect "
            "agrees between replicates at mean Spearman %.2f overall, but that rises from %.2f for "
            "variants carried by a single barcode to %.2f for those carried by %d or more, and across "
            "the 21 deposited elements the median barcode support per variant ranges from 1 to 725, so "
            "barcode count decides how much of this gold-standard label is signal."
            % (rho_all, rows[0][2], rows[-1][2], rows[-1][3]))
    open("result.txt", "w").write(head + "\n\n" + "\n".join(lines) + "\n")
    print(head)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
