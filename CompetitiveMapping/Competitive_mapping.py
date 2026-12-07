#!/usr/bin/env python3
"""
Overlaid coverage plot for competitively mapped reads.

What it does
------------
1. Reads per_read_assignment.tsv (made by competitive_mapping.py) to find ALL
   read categories (e.g. Sanger_Group, Estrela_Group, ambiguous, unassigned).
2. Maps the reads of every category to EVERY genome listed in GENOMES.
3. Draws ONE plot with all genomes overlaid on the same axes.
   Colour = read category, line style = genome.

Needs: minimap2, samtools, pysam, matplotlib, numpy
"""

import logging
import os
import re
import shlex
import subprocess
from collections import Counter

import matplotlib
matplotlib.use("Agg")                      # no display needed (server friendly)
import matplotlib.pyplot as plt
import numpy as np
import pysam

# =============================================================================
# CONFIGURATION - Set all paths here (full paths).
# =============================================================================

# Folder made by competitive_mapping.py (has per_read_assignment.tsv and
# reads_<category>.fastq files)
MAPPING_FOLDER = "/home/viroicbas2023/Documents/Andreia/AndreiaHanta/Placement/Separated_Reads/Sanger/Competitive_Mapping"

# Where everything from this script is saved
OUTPUT_FOLDER = "/home/viroicbas2023/Documents/Andreia/AndreiaHanta/Placement/Separated_Reads/Sanger/Group_Coverage"

# Genomes to plot: any number. label -> FASTA.
# Every sequence inside each FASTA gets its own panel.
GENOMES = {
    "Sanger": "/home/viroicbas2023/Documents/Andreia/AndreiaHanta/Placement/Separated_Reads/Sanger/Sanger_Reference.fasta",
    "Estrela": "/home/viroicbas2023/Documents/Andreia/AndreiaHanta/Placement/Separated_Reads/Sanger/RegioSanger_Pvga_Asssembly_Estrela.fasta",
}

THREADS = 32

# Categories you do NOT want in the plot, e.g. ["unassigned"]. Empty = use all.
EXCLUDE_CATEGORIES = []

# Optional colours per category (hex). Anything not listed gets an automatic colour.
CUSTOM_COLORS = {
    # "Sanger_Group": "#81B7A6",
    # "Estrela_Group": "#E76F51",
}

SMOOTH_WINDOW = 50       # moving average window in bp (1 = no smoothing)
MIN_MAPQ = 0             # ignore alignments with lower MAPQ
MIN_ALIGNED_LEN = 100    # ignore alignments shorter than this (bp)
LOG_Y = False            # True = log scale on the depth axis
FILL_ALPHA = 0.15        # transparent fill under each line (0 = lines only)

# X axis: "bp" = position in each genome's own coordinates
#         "relative" = 0-100 % of each genome (use if genomes differ in length/coordinates)
X_MODE = "bp"

# Line style per genome, used in the order of GENOMES (one style per sequence)
LINESTYLES = ["-", "--", ":", "-."]

# =============================================================================

PALETTE = ['#264653', '#2A9D8F', '#E76F51', '#0081A7', '#9A031E',
           '#F77F00', '#0F4C5C', '#FF595E']
FIXED_COLORS = {"ambiguous": "#F4A261", "unassigned": "#B0B0B0"}


def setup_logging(output_folder):
    """Log to a file and to the screen at the same time."""
    log_file = os.path.join(output_folder, "genome_overlay_log.txt")
    logging.basicConfig(filename=log_file, level=logging.INFO,
                        format='%(asctime)s - %(levelname)s - %(message)s')
    logging.getLogger().addHandler(logging.StreamHandler())


def run_command(command):
    """Run a shell command and stop if it fails."""
    logging.info(f"Running command: {command}")
    subprocess.run(command, shell=True, check=True)


def read_fasta(path):
    """Return {sequence_name: sequence}."""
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


def safe(text):
    """Make a string safe to use in a file name."""
    return re.sub(r"[^A-Za-z0-9._-]", "_", text)


def get_categories(tsv_path):
    """Count reads per category in the TSV. Returns an ordered list of (category, n)."""
    counts = Counter()
    with open(tsv_path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = header.index("category")
        for line in fh:
            counts[line.rstrip("\n").split("\t")[idx]] += 1
    groups = [c for c, _ in counts.most_common() if c not in FIXED_COLORS]
    tail = [c for c in ("ambiguous", "unassigned") if c in counts]
    return [(c, counts[c]) for c in groups + tail if c not in EXCLUDE_CATEGORIES]


def map_reads(ref_fasta, reads_fastq, bam_file):
    """Map reads to one reference and write a sorted, indexed BAM."""
    run_command(
        f"minimap2 -ax map-ont -t {THREADS} {shlex.quote(ref_fasta)} {shlex.quote(reads_fastq)} "
        f"| samtools sort -@ 4 -o {shlex.quote(bam_file)}"
    )
    run_command(f"samtools index {shlex.quote(bam_file)}")


def get_coverage(bam_file, ref_length):
    """Depth at every position of the reference (no depth cap)."""
    diff = np.zeros(ref_length + 1, dtype=np.int64)
    n_reads = 0
    with pysam.AlignmentFile(bam_file, "rb") as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if read.mapping_quality < MIN_MAPQ:
                continue
            if read.query_alignment_length < MIN_ALIGNED_LEN:
                continue
            for start, end in read.get_blocks():     # aligned stretches only
                diff[start] += 1
                diff[end] -= 1
            n_reads += 1
    return np.cumsum(diff)[:ref_length], n_reads


def smooth_data(coverage, window_size):
    """Moving average that keeps the same length as the input."""
    if window_size <= 1:
        return coverage.astype(float)
    kernel = np.ones(window_size)
    return np.convolve(coverage, kernel, mode="same") / np.convolve(np.ones(len(coverage)), kernel, mode="same")


def darken_color(color, factor=0.8):
    """Darker version of a hex colour (used for the line on top of the fill)."""
    r, g, b = [int(color[i:i + 2], 16) for i in (1, 3, 5)]
    return f'#{int(r * factor):02x}{int(g * factor):02x}{int(b * factor):02x}'


def plot_overlay(panels, categories, colors, output_folder):
    """panels = list of dicts: title, length, depth{category: array}"""
    fig, ax = plt.subplots(figsize=(13, 6))

    for i, panel in enumerate(panels):
        style = LINESTYLES[i % len(LINESTYLES)]
        if X_MODE == "relative":
            x = np.linspace(0, 100, panel["length"])
        else:
            x = np.arange(1, panel["length"] + 1)
        for cat, n_reads in categories:
            if cat not in panel["depth"]:
                continue
            y = smooth_data(panel["depth"][cat], SMOOTH_WINDOW)
            if FILL_ALPHA > 0:
                ax.fill_between(x, y, color=colors[cat], alpha=FILL_ALPHA, lw=0)
            ax.plot(x, y, color=darken_color(colors[cat]), lw=1.2, linestyle=style,
                    label=f"{cat} on {panel['label']} (n={n_reads})")

    ax.set_title("Genome Coverage Depth by read category", color='#333333')
    ax.set_xlabel("Position on Genome (% of length)" if X_MODE == "relative"
                  else "Position on Genome (bp)", color='#333333')
    ax.set_ylabel("Coverage Depth", color='#333333')
    ax.grid(True, color='#333333', alpha=0.3)
    if LOG_Y:
        ax.set_yscale("symlog")
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        path = os.path.join(output_folder, f"genome_overlay.{ext}")
        fig.savefig(path, dpi=200, bbox_inches="tight")
        logging.info(f"Plot saved to: {path}")


def main():
    os.makedirs(OUTPUT_FOLDER, exist_ok=True)
    os.makedirs(os.path.join(OUTPUT_FOLDER, "refs"), exist_ok=True)
    os.makedirs(os.path.join(OUTPUT_FOLDER, "bam"), exist_ok=True)
    setup_logging(OUTPUT_FOLDER)

    # 1. All categories from the TSV
    tsv = os.path.join(MAPPING_FOLDER, "per_read_assignment.tsv")
    categories = get_categories(tsv)
    logging.info(f"Categories in TSV: {categories}")

    # Keep only categories that have a non-empty FASTQ
    usable = []
    fastqs = {}
    for cat, n in categories:
        fq = os.path.join(MAPPING_FOLDER, f"reads_{cat}.fastq")
        if os.path.exists(fq) and os.path.getsize(fq) > 0:
            usable.append((cat, n))
            fastqs[cat] = fq
        else:
            logging.warning(f"Skipping {cat}: {fq} missing or empty")
    categories = usable

    # Colours
    colors, i = {}, 0
    for cat, _ in categories:
        if cat in CUSTOM_COLORS:
            colors[cat] = CUSTOM_COLORS[cat]
        elif cat in FIXED_COLORS:
            colors[cat] = FIXED_COLORS[cat]
        else:
            colors[cat] = PALETTE[i % len(PALETTE)]
            i += 1

    # 2. Map every category to every genome sequence
    panels = []
    summary = ["genome\tsequence\tcategory\treads_in_bam\tmean_depth\tmax_depth\tpct_covered"]
    for label, fasta in GENOMES.items():
        for seq_name, seq in read_fasta(fasta).items():
            ref_file = os.path.join(OUTPUT_FOLDER, "refs", f"{safe(label)}__{safe(seq_name)}.fasta")
            with open(ref_file, "w") as out:
                out.write(f">{seq_name}\n{seq}\n")

            depth = {}
            for cat, _ in categories:
                bam = os.path.join(OUTPUT_FOLDER, "bam",
                                   f"{safe(cat)}_on_{safe(label)}__{safe(seq_name)}.bam")
                map_reads(ref_file, fastqs[cat], bam)
                cov, n_reads = get_coverage(bam, len(seq))
                depth[cat] = cov
                logging.info(f"{cat} on {label}/{seq_name}: {n_reads} reads, "
                             f"mean depth {cov.mean():.1f}")
                summary.append(f"{label}\t{seq_name}\t{cat}\t{n_reads}\t{cov.mean():.2f}\t"
                               f"{cov.max()}\t{100 * (cov > 0).mean():.1f}")

            panels.append({"label": f"{label}:{seq_name} ({len(seq)} bp)",
                           "length": len(seq), "depth": depth})

    with open(os.path.join(OUTPUT_FOLDER, "coverage_summary.tsv"), "w") as out:
        out.write("\n".join(summary) + "\n")

    # 3. Plot
    plot_overlay(panels, categories, colors, OUTPUT_FOLDER)
    logging.info(f"Done! All output files are stored in: {OUTPUT_FOLDER}")


if __name__ == "__main__":
    main()