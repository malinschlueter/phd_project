import csv
from pathlib import Path
import csv
import numpy as np
import subprocess
import pandas as pd
from Bio import SeqIO, Align
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

FIGURE_DIRECTORY = Path("~/Sciebo/ObsidianVault/figures/01_MDS/MDS1/analysis/sequence_similarity").expanduser()
FIGURE_DIRECTORY.mkdir(parents=True, exist_ok=True)


def csv_to_fasta(csv_file, fasta_file, id_column, sequence_column, output_dir):
    csv_path = Path(f"{output_dir}/{csv_file}")
    fasta_path = Path(f"{output_dir}/{fasta_file}")

    with csv_path.open("r", newline="", encoding="utf-8") as source:
        reader = csv.DictReader(source)

        if not {id_column, sequence_column}.issubset(reader.fieldnames or []):
            raise ValueError(
                'CSV must contain "Target" and "Sequence" columns'
            )

        with fasta_path.open("w", encoding="utf-8") as output:
            for row in reader:
                target = row[id_column].strip()
                sequence = row[sequence_column].strip()

                if not target:
                    raise ValueError("A row has an empty Target value")

                if not sequence:
                    raise ValueError("A row has an empty Sequence value")

                output.write(f">{target}\n")
                output.write(f"{sequence}\n")

def sequence_alignment(fasta_file, output_dir):

    # takes a fasta file as input
    # returns a similarity matrix

    records = list(SeqIO.parse(f"{output_dir}/{fasta_file}", "fasta"))
    n = len(records)
    ids = [r.id for r in records]

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"  # or "global"

    # --- Protein settings ---
    aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")

    # Self-scores (the maximum achievable for each sequence)
    self_score = [aligner.score(r.seq, r.seq) for r in records]

    sim = np.zeros((n, n))
    for i in range(n):
        sim[i, i] = 1.0
        for j in range(i + 1, n):
            s = aligner.score(records[i].seq, records[j].seq)
            sim[i, j] = sim[j, i] = s / np.sqrt(self_score[i] * self_score[j])

    return sim, ids


def heatmap(ids, np_array, name):
    n = len(ids)
    diag = np.eye(n, dtype=bool)

    # takes similarity matrix and ids from sequence_alignment as input
    # creates a heatmap of the similarity matrix

    off_diag = np_array[~diag]
    vmin, vmax = off_diag.min(), off_diag.max()

    # Negative = orange, 0 = white, positive = blue
    cmap = LinearSegmentedColormap.from_list(
    "similarity", ["#edf5ff", "#4589ff", "#001141"]
)
    cmap.set_bad("white")  # diagonal
    norm = TwoSlopeNorm(vmin=vmin, vcenter=0, vmax=vmax)

    fig, ax = plt.subplots(figsize=(n * 0.5, n * 0.5))
    im = ax.imshow(np.ma.masked_where(diag, np_array), cmap=cmap, norm=norm)

    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("Similarity")
    cbar.outline.set_visible(False)

    ax.set_xticks(range(n), labels=ids, rotation=45, ha="right", rotation_mode="anchor")
    ax.set_yticks(range(n), labels=ids)

    # White lines between cells, no frame
    ax.set_xticks(np.arange(-0.5, n), minor=True)
    ax.set_yticks(np.arange(-0.5, n), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.5)
    ax.tick_params(which="both", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)

    # Dark text on light cells, white text on saturated cells
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            value = np_array[i, j]
            ax.text(j, i, f"{value:.2f}", ha="center", va="center",
                    fontsize=7, color="white" if abs(value) > 0.3 else "#333333")

    ax.set_title("Sequence Similarity")
    fig.tight_layout()
    fig.savefig(FIGURE_DIRECTORY / f"{name}.png", dpi=300, bbox_inches="tight")

def mmseqs2_alignment(fasta_file, output_dir):
    fasta = Path(f"{output_dir}/{fasta_file}")
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    out_prefix = Path(f"{output_dir}/mmseqs_out/result")
    tmp_dir = Path(f"{output_dir}/mmseqs_out/tmp")
    out_prefix.parent.mkdir(exist_ok=True)

    cmd = [
    "mmseqs", "easy-cluster",
    str(fasta), str(out_prefix), str(tmp_dir),
    "--min-seq-id", "0.3",
    "-c", "0.8",
    "--cov-mode", "0",
    ] 

    subprocess.run(cmd, check=True)  

    # Results are stored in out_prefix, including a cluster.tsv file
    clusters = pd.read_csv(
        f"{out_prefix}_cluster.tsv", sep="\t",
        header=None, names=["cluster", "seq"],
    )

    n_seqs = len(list(SeqIO.parse(fasta, "fasta")))
    n_cluster = clusters["cluster"].nunique()
    redundant_clusters = (
        clusters.groupby("cluster")["seq"]
        .apply(list)
        .loc[lambda members: members.map(len) > 1]
    )

    with open(f"{output_dir}/mmseqs2_summary_{fasta_file}.txt", "w") as f:
        f.write(f"Number of sequences: {n_seqs}\n")
        f.write(f"Number of clusters: {n_cluster}\n")
        f.write("Redundant clusters:\n")
        for cluster_id, members in redundant_clusters.items():
            f.write(f"Cluster {cluster_id}: {len(members)} sequences\n")
            for member in members:
                f.write(f"  - {member}\n")
