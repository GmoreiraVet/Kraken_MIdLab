#!/usr/bin/env python3
"""
Competitive mapping of ONT reads against several reference groups (e.g. one
FASTA per virus/genus), read separation by best alignment, and summary plots.

Requires: minimap2 on PATH, Python 3.8+, matplotlib, numpy.
    mamba install -c conda-forge -c bioconda minimap2 matplotlib numpy

How it works
------------
1. All reference FASTAs are concatenated into one file, each sequence renamed
   "<group>__<original_name>" so the group can be recovered from the hit.
2. Every read is mapped ONCE against this combined reference, keeping
   secondary alignments, so references from different groups compete directly.
3. For each read, the best alignment score (AS) per group is taken.
   Read is assigned to the group with the highest score, unless the margin
   over the runner-up is too small (-> "ambiguous") or nothing passes the
   filters (-> "unassigned").
4. Reads are written to one FASTQ per group, and a per-read table and
   plots are produced.
"""

import gzip
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

# =============================== CONFIG =====================================
# Reads (FASTQ or FASTQ.GZ)
READS = "/home/viroicbas2023/Documents/Andreia/AndreiaHanta/Placement/Separated_Reads/Sanger/Sanger_Region_Reads/concatenated_sequences.fastq"

# Reference groups: group name -> FASTA with one or many sequences.
# A "group" can be a single genome or a set of references for a genus.
REF_GROUPS = {
    "Estrelavirus_Group": "/home/viroicbas2023/Documents/Andreia/AndreiaHanta/Placement/Separated_Reads/Sanger/RegioSanger_Pvga_Asssembly_Estrela.fasta",
    "Orthohantavirus_Group": "/home/viroicbas2023/Documents/Andreia/AndreiaHanta/Placement/Separated_Reads/Sanger/orthohanta_RegioSanger.fasta",
}

OUTDIR = "/home/viroicbas2023/Documents/Andreia/AndreiaHanta/Placement/Separated_Reads/Sanger/OrthohantaVsEstrela_RegisaoSanger"
THREADS = 32

# minimap2 settings. For divergent viruses you can lower k, e.g. "-k 11 -w 5"
MINIMAP2_PRESET = "map-ont"
MINIMAP2_EXTRA = ""

# Alignment filters (applied per alignment before groups are compared)
MIN_ALIGNED_FRAC = 0.50   # fraction of the read that must be aligned
MIN_SCORE = 100           # minimum minimap2 alignment score (AS tag)

# Assignment rule: (best - second_best) / best must be >= MIN_MARGIN.
# Reads below this are "ambiguous". Raise it for stricter separation.
MIN_MARGIN = 0.10

# Plot settings
MAX_SCATTER_POINTS = 50000
TOP_REFS_IN_PLOT = 15
# ============================================================================

AMBIG = "ambiguous"
UNASSIGNED = "unassigned"
SEP = "__"


def open_text(path):
    path = str(path)
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def build_combined_reference(outdir):
    combined = outdir / "combined_reference.fasta"
    with open(combined, "w") as out:
        for group, fasta in REF_GROUPS.items():
            n = 0
            with open_text(fasta) as fh:
                for line in fh:
                    if line.startswith(">"):
                        name = line[1:].split()[0]
                        out.write(f">{group}{SEP}{name}\n")
                        n += 1
                    else:
                        out.write(line)
            print(f"[ref] {group}: {n} sequences from {fasta}")
    return combined


def parse_cigar(cigar):
    """Return (read_length_from_cigar, aligned_query_bases)."""
    qlen = aligned = num = 0
    for ch in cigar:
        if ch.isdigit():
            num = num * 10 + int(ch)
        else:
            if ch in "MI=X":
                aligned += num
                qlen += num
            elif ch in "SH":
                qlen += num
            num = 0
    return qlen, aligned


def run_minimap2(reads, ref, threads):
    cmd = ["minimap2", "-ax", MINIMAP2_PRESET, "-t", str(threads),
           "--secondary=yes", "-N", "100", "-p", "0.5", "--sam-hit-only"]
    if MINIMAP2_EXTRA:
        cmd += MINIMAP2_EXTRA.split()
    cmd += [str(ref), str(reads)]
    print("[map] " + " ".join(cmd))
    return subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)


def collect_scores(proc):
    """read -> {group: (best_AS, best_ref)}, plus read -> mapq of primary."""
    best = defaultdict(dict)
    n_aln = 0
    for line in proc.stdout:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        flag = int(f[1])
        if flag & 4 or flag & 2048:      # unmapped or supplementary
            continue
        rname, cigar = f[2], f[5]
        qlen, aligned = parse_cigar(cigar)
        if qlen == 0 or aligned / qlen < MIN_ALIGNED_FRAC:
            continue
        score = None
        for tag in f[11:]:
            if tag.startswith("AS:i:"):
                score = int(tag[5:])
                break
        if score is None or score < MIN_SCORE:
            continue
        group, _, ref = rname.partition(SEP)
        n_aln += 1
        cur = best[f[0]].get(group)
        if cur is None or score > cur[0]:
            best[f[0]][group] = (score, ref)
    if proc.wait() != 0:
        sys.exit("minimap2 failed")
    print(f"[map] {n_aln} alignments kept, {len(best)} reads with a hit")
    return best


def assign(scores):
    """Return (category, margin, best_ref) for one read."""
    if not scores:
        return UNASSIGNED, 0.0, ""
    ranked = sorted(scores.items(), key=lambda kv: kv[1][0], reverse=True)
    top_group, (top_score, top_ref) = ranked[0]
    if len(ranked) == 1:
        return top_group, 1.0, top_ref
    margin = (top_score - ranked[1][1][0]) / top_score
    if margin < MIN_MARGIN:
        return AMBIG, margin, top_ref
    return top_group, margin, top_ref


def split_fastq(reads, categories, outdir):
    """Write one FASTQ per category and return read lengths per read."""
    handles = {}
    lengths = {}
    with open_text(reads) as fh:
        while True:
            header = fh.readline()
            if not header:
                break
            seq = fh.readline()
            plus = fh.readline()
            qual = fh.readline()
            rid = header[1:].split()[0]
            cat = categories.get(rid, UNASSIGNED)
            lengths[rid] = len(seq.strip())
            if cat not in handles:
                handles[cat] = open(outdir / f"reads_{cat}.fastq", "w")
            handles[cat].write(header + seq + plus + qual)
    for h in handles.values():
        h.close()
    return lengths


def make_plots(table, lengths, outdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    groups = list(REF_GROUPS)
    cmap = plt.get_cmap("tab10")
    colors = {g: cmap(i) for i, g in enumerate(groups)}
    colors[AMBIG] = "#f0a30a"
    colors[UNASSIGNED] = "#b0b0b0"
    cats = groups + [AMBIG, UNASSIGNED]

    fig, ax = plt.subplots(2, 2, figsize=(13, 10))

    # A. Read counts per category
    counts = Counter(r["category"] for r in table)
    vals = [counts.get(c, 0) for c in cats]
    bars = ax[0, 0].bar(cats, vals, color=[colors[c] for c in cats])
    total = sum(vals) or 1
    for b, v in zip(bars, vals):
        ax[0, 0].text(b.get_x() + b.get_width() / 2, v, f"{v}\n({100*v/total:.1f}%)",
                      ha="center", va="bottom", fontsize=8)
    ax[0, 0].set_ylabel("Reads")
    ax[0, 0].set_title("A. Reads per category")
    ax[0, 0].tick_params(axis="x", rotation=30)

    # B. Score of first two groups against each other
    if len(groups) >= 2:
        g1, g2 = groups[0], groups[1]
        pts = [r for r in table if r["scores"].get(g1, 0) or r["scores"].get(g2, 0)]
        if len(pts) > MAX_SCATTER_POINTS:
            rng = np.random.default_rng(1)
            pts = [pts[i] for i in rng.choice(len(pts), MAX_SCATTER_POINTS, replace=False)]
        x = [p["scores"].get(g1, 0) for p in pts]
        y = [p["scores"].get(g2, 0) for p in pts]
        c = [colors.get(p["category"], "#b0b0b0") for p in pts]
        ax[0, 1].scatter(x, y, c=c, s=4, alpha=0.4, linewidths=0)
        lim = max(max(x, default=1), max(y, default=1))
        ax[0, 1].plot([0, lim], [0, lim], "k--", lw=0.8)
        ax[0, 1].set_xlabel(f"Best alignment score vs {g1}")
        ax[0, 1].set_ylabel(f"Best alignment score vs {g2}")
        ax[0, 1].set_title("B. Competing scores per read (dashed = tie)")

    # C. Read length distribution per category
    bins = np.histogram_bin_edges(list(lengths.values()) or [0, 1], bins=60)
    for cat in cats:
        ls = [lengths[r["read"]] for r in table if r["category"] == cat and r["read"] in lengths]
        if ls:
            ax[1, 0].hist(ls, bins=bins, histtype="step", lw=1.5,
                          color=colors[cat], label=f"{cat} (n={len(ls)})")
    ax[1, 0].set_xlabel("Read length (bp)")
    ax[1, 0].set_ylabel("Reads")
    ax[1, 0].set_yscale("log")
    ax[1, 0].set_title("C. Read length by category")
    ax[1, 0].legend(fontsize=8)

    # D. Top references by assigned reads
    ref_counts = Counter((r["category"], r["best_ref"]) for r in table
                         if r["category"] in groups)
    top = ref_counts.most_common(TOP_REFS_IN_PLOT)[::-1]
    labels = [f"{ref} [{g}]" for (g, ref), _ in top]
    ax[1, 1].barh(labels, [n for _, n in top], color=[colors[g] for (g, _), _ in top])
    ax[1, 1].set_xlabel("Assigned reads")
    ax[1, 1].set_title(f"D. Top {len(top)} best-hit references")
    ax[1, 1].tick_params(axis="y", labelsize=7)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"competitive_mapping_summary.{ext}", dpi=200)
    print(f"[plot] saved {outdir}/competitive_mapping_summary.png/.pdf")


def main():
    outdir = Path(OUTDIR)
    outdir.mkdir(parents=True, exist_ok=True)

    combined = build_combined_reference(outdir)
    best = collect_scores(run_minimap2(READS, combined, THREADS))

    categories, info = {}, {}
    for rid, scores in best.items():
        cat, margin, ref = assign(scores)
        categories[rid] = cat
        info[rid] = (margin, ref, {g: s for g, (s, _) in scores.items()})

    lengths = split_fastq(READS, categories, outdir)

    table = []
    for rid in lengths:
        cat = categories.get(rid, UNASSIGNED)
        margin, ref, scores = info.get(rid, (0.0, "", {}))
        table.append({"read": rid, "category": cat, "margin": margin,
                      "best_ref": ref, "scores": scores})

    groups = list(REF_GROUPS)
    with open(outdir / "per_read_assignment.tsv", "w") as out:
        out.write("read\tlength\tcategory\tmargin\tbest_ref\t"
                  + "\t".join(f"score_{g}" for g in groups) + "\n")
        for r in table:
            out.write(f"{r['read']}\t{lengths[r['read']]}\t{r['category']}\t"
                      f"{r['margin']:.3f}\t{r['best_ref']}\t"
                      + "\t".join(str(r["scores"].get(g, 0)) for g in groups) + "\n")

    counts = Counter(r["category"] for r in table)
    with open(outdir / "summary.tsv", "w") as out:
        out.write("category\treads\tfraction\n")
        for c in groups + [AMBIG, UNASSIGNED]:
            out.write(f"{c}\t{counts.get(c, 0)}\t{counts.get(c, 0)/max(len(table), 1):.4f}\n")
    print("[summary]", dict(counts))

    make_plots(table, lengths, outdir)
    print(f"[done] outputs in {outdir}/")


if __name__ == "__main__":
    main()