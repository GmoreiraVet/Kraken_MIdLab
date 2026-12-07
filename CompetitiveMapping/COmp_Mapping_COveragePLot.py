#!/usr/bin/env python3
"""
Sister script to competitive_mapping.py.

Takes the read sets it produced (reads_Group1.fastq, reads_Group2.fastq, ...)
and draws pileup / coverage plots along each group's reference genome, so you
can see WHERE along the genome differently assigned reads fall and at what depth.

Layout: one panel per reference (Group1 reference on top, Group2 reference
below, ...). In each panel, every read set is drawn as a coloured coverage
profile. Reads assigned to the group that owns the reference should pile up
well; reads from the other group show where the two viruses are similar
enough for cross-mapping.

Requires: minimap2 on PATH, Python 3.8+, matplotlib, numpy.
"""

import subprocess
import sys
from collections import Counter
from pathlib import Path

# =============================== CONFIG =====================================
# Output folder of competitive_mapping.py
MAPPING_OUTDIR = "/home/viroicbas2023/Documents/Andreia/AndreiaHanta/Placement/Separated_Reads/Sanger/Competitive_Mapping"

# Same group -> FASTA dictionary as in competitive_mapping.py
REF_GROUPS = {
    "Sanger_Group": "/home/viroicbas2023/Documents/Andreia/AndreiaHanta/Placement/Separated_Reads/Sanger/Sanger_Reference.fasta",
    "Estrela_Group": "/home/viroicbas2023/Documents/Andreia/AndreiaHanta/Placement/Separated_Reads/Sanger/RegioSanger_Pvga_Asssembly_Estrela.fasta",
}

# Reference sequence to draw for each group.
# None = automatically use the reference that received most reads of that
# group (taken from per_read_assignment.tsv). Or set a sequence name, e.g.
# {"Group1": "MN123456.1", "Group2": None}
REF_SEQ_NAME = {"Estrela_Group": None, "Sanger_Group": None}

# Read sets to map and draw (files are reads_<name>.fastq in MAPPING_OUTDIR).
# Add "ambiguous" to see where ambiguous reads pile up.
READ_SETS = ["Estrela_Group", "Sanger_Group", "ambiguous"]

OUTDIR = "/home/viroicbas2023/Documents/Andreia/AndreiaHanta/Placement/CompetitiveMapping/group_coverage_out"
THREADS = 8
MINIMAP2_PRESET = "map-ont"
MINIMAP2_EXTRA = ""      # e.g. "-k 11 -w 5" for divergent references

MIN_MAPQ = 0             # minimum MAPQ for an alignment to count
MIN_ALIGNED_LEN = 100    # minimum aligned bases for an alignment to count
SMOOTH_WINDOW = 1        # moving-average window in bp (1 = no smoothing)
LOG_Y = False            # log scale on depth axis
SHARE_Y = True           # same y-axis max across reference panels
# ============================================================================

SEP = "__"
COLORS = {"ambiguous": "#f0a30a"}


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def top_reference(group, tsv):
    """Reference with most assigned reads for a group."""
    counts = Counter()
    with open(tsv) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        ic, ir = header.index("category"), header.index("best_ref")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[ic] == group and f[ir]:
                counts[f[ir]] += 1
    if not counts:
        sys.exit(f"No reads assigned to {group} in {tsv}")
    return counts.most_common(1)[0][0]


def pick_references(outdir):
    tsv = Path(MAPPING_OUTDIR) / "per_read_assignment.tsv"
    refs = {}
    for group, fasta in REF_GROUPS.items():
        seqs = read_fasta(fasta)
        name = REF_SEQ_NAME.get(group) or top_reference(group, tsv)
        if name not in seqs:
            sys.exit(f"Reference '{name}' not found in {fasta}")
        path = outdir / f"ref_{group}.fasta"
        with open(path, "w") as out:
            out.write(f">{name}\n{seqs[name]}\n")
        refs[group] = (name, len(seqs[name]), path)
        print(f"[ref] {group}: using {name} ({len(seqs[name])} bp)")
    return refs


def cigar_blocks(cigar):
    """Yield (op, length)."""
    num = 0
    for ch in cigar:
        if ch.isdigit():
            num = num * 10 + int(ch)
        else:
            yield ch, num
            num = 0


def depth_from_mapping(ref_fa, reads_fq, ref_len):
    cmd = ["minimap2", "-ax", MINIMAP2_PRESET, "-t", str(THREADS), "--sam-hit-only"]
    if MINIMAP2_EXTRA:
        cmd += MINIMAP2_EXTRA.split()
    cmd += [str(ref_fa), str(reads_fq)]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)

    import numpy as np
    diff = np.zeros(ref_len + 1, dtype=np.int64)
    n = 0
    for line in proc.stdout:
        if line.startswith("@"):
            continue
        f = line.split("\t", 9)
        flag = int(f[1])
        if flag & (4 | 256 | 2048):          # unmapped, secondary, supplementary
            continue
        if int(f[4]) < MIN_MAPQ:
            continue
        pos = int(f[3]) - 1
        blocks = list(cigar_blocks(f[5]))
        aligned = sum(l for op, l in blocks if op in "M=X")
        if aligned < MIN_ALIGNED_LEN:
            continue
        for op, l in blocks:
            if op in "M=X":
                diff[pos] += 1
                diff[min(pos + l, ref_len)] -= 1
                pos += l
            elif op in "DN":
                pos += l
        n += 1
    proc.wait()
    return np.cumsum(diff)[:ref_len], n


def smooth(arr, w):
    import numpy as np
    if w <= 1:
        return arr
    return np.convolve(arr, np.ones(w) / w, mode="same")


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    outdir = Path(OUTDIR)
    outdir.mkdir(parents=True, exist_ok=True)
    refs = pick_references(outdir)

    cmap = plt.get_cmap("tab10")
    for i, g in enumerate(REF_GROUPS):
        COLORS.setdefault(g, cmap(i))

    read_files = {}
    for rs in READ_SETS:
        fq = Path(MAPPING_OUTDIR) / f"reads_{rs}.fastq"
        if fq.exists() and fq.stat().st_size > 0:
            read_files[rs] = fq
        else:
            print(f"[warn] skipping {rs}: {fq} missing or empty")

    depths = {}
    for rgroup, (rname, rlen, rfa) in refs.items():
        for rs, fq in read_files.items():
            d, n = depth_from_mapping(rfa, fq, rlen)
            depths[(rgroup, rs)] = d
            print(f"[map] {rs} reads -> {rgroup} ref {rname}: {n} alignments, "
                  f"mean depth {d.mean():.1f}")

    # Depth table
    with open(outdir / "depth_per_position.tsv", "w") as out:
        out.write("reference_group\treference\tposition\t"
                  + "\t".join(f"depth_{rs}" for rs in read_files) + "\n")
        for rgroup, (rname, rlen, _) in refs.items():
            for p in range(rlen):
                out.write(f"{rgroup}\t{rname}\t{p + 1}\t"
                          + "\t".join(str(depths[(rgroup, rs)][p]) for rs in read_files) + "\n")

    # Summary table
    with open(outdir / "depth_summary.tsv", "w") as out:
        out.write("reference_group\treference\tread_set\tmean_depth\tmax_depth\tpct_covered\n")
        for rgroup, (rname, rlen, _) in refs.items():
            for rs in read_files:
                d = depths[(rgroup, rs)]
                out.write(f"{rgroup}\t{rname}\t{rs}\t{d.mean():.2f}\t{d.max()}\t"
                          f"{100 * (d > 0).mean():.1f}\n")

    # Plot
    n_ref = len(refs)
    fig, axes = plt.subplots(n_ref, 1, figsize=(13, 3.6 * n_ref), squeeze=False,
                             sharey=SHARE_Y)
    for ax, (rgroup, (rname, rlen, _)) in zip(axes[:, 0], refs.items()):
        x = np.arange(1, rlen + 1)
        for rs in read_files:
            y = smooth(depths[(rgroup, rs)].astype(float), SMOOTH_WINDOW)
            ax.fill_between(x, y, step="mid", alpha=0.45, color=COLORS[rs], lw=0)
            ax.plot(x, y, color=COLORS[rs], lw=0.8, label=f"{rs} reads")
        ax.set_xlim(1, rlen)
        ax.set_ylabel("Depth")
        ax.set_title(f"Reference: {rgroup}  ({rname}, {rlen} bp)", loc="left")
        if LOG_Y:
            ax.set_yscale("symlog")
        ax.legend(loc="upper right", fontsize=8, ncol=len(read_files))
    axes[-1, 0].set_xlabel("Position on reference (bp)")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"group_coverage.{ext}", dpi=200)
    print(f"[done] outputs in {outdir}/")


if __name__ == "__main__":
    main()