from pathlib import Path
import numpy as np
import subprocess
import pandas as pd
from Bio import SeqIO, Align
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

FIGURE_DIRECTORY = Path("~/Sciebo/ObsidianVault/figures/01_MDS/MDS1/analysis/sequence_similarity").expanduser()
FIGURE_DIRECTORY.mkdir(parents=True, exist_ok=True)

# Settings 
GAP_OPEN = -10
GAP_EXTEND = -0.5
SUBSTITUTION_MATRICES = "BLOSUM62"




def dataframe_to_fasta(df: pd.DataFrame, fasta_file: str | Path, id_column: str, sequence_column: str,) -> None:
    fasta_path = Path(fasta_file)
    fasta_path.parent.mkdir(parents=True, exist_ok=True)

    missing_columns = {id_column, sequence_column} - set(df.columns)
    if missing_columns:
        raise ValueError(
            f"Missing columns: {', '.join(sorted(missing_columns))}"
        )

    with fasta_path.open("w", encoding="utf-8") as output:
        for _, row in df.iterrows():
            target = str(row[id_column]).strip()
            sequence = str(row[sequence_column]).strip()

            if not target or target.lower() == "nan":
                raise ValueError("A row has an empty ID value")

            if not sequence or sequence.lower() == "nan":
                raise ValueError("A row has an empty sequence value")

            output.write(f">{target}\n")
            output.write(f"{sequence}\n")


def pairwise_identity(seq_a, seq_b, aligner, denominator="alignment"):
    # Fraction of identical aligned residues in the best-scoring global alignment.
    # denominator: "alignment" (alignment length incl. gaps),
    #              "paired"    (columns with a residue on both sides, gap columns excluded),
    #              "shorter"   (length of the shorter sequence),
    #              "longer"    (length of the longer sequence)
    alignment = aligner.align(seq_a, seq_b)[0]
    counts = alignment.counts()
    identities = counts.identities
 
    if denominator == "alignment":
        length = alignment.shape[1]
    elif denominator == "paired":
        length = counts.identities + counts.mismatches
    elif denominator == "shorter":
        length = min(len(seq_a), len(seq_b))
    elif denominator == "longer":
        length = max(len(seq_a), len(seq_b))
    else:
        raise ValueError("denominator must be 'alignment', 'paired', 'shorter' or 'longer'")
 
    return identities / length if length else 0.0


def sequence_alignment(fasta_file, denominator="alignment"):

    # takes a fasta file as input
    # returns a pairwise sequence identity matrix (0 to 1) and the sequence ids

    records = list(SeqIO.parse(fasta_file, "fasta"))
    n = len(records)
    ids = [r.id for r in records]

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"

    # --- Protein settings ---
    aligner.substitution_matrix = Align.substitution_matrices.load(SUBSTITUTION_MATRICES)
    aligner.open_gap_score = GAP_OPEN
    aligner.extend_gap_score = GAP_EXTEND

    sim = np.eye(n)
    for i in range(n):
        for j in range(i + 1, n):
            sim[i, j] = sim[j, i] = pairwise_identity(
                records[i].seq, records[j].seq, aligner, denominator=denominator
            )

    return sim, ids


def heatmap(ids, np_array, name, vmin=0.0, vmax=1.0, denominator="alignment"):
    n = len(ids)
    diag = np.eye(n, dtype=bool)

    # takes identity matrix and ids from sequence_alignment as input
    # creates a heatmap of the identity matrix
    # vmin/vmax: color limits, identical for all targets by default (0 to 1);
    # pass None to take the limits from this matrix instead

    off_diag = np_array[~diag]
    data_max = float(np.max(off_diag))
    vmin = float(np.min(off_diag)) if vmin is None else vmin
    vmax = data_max if vmax is None else vmax

    norm = plt.Normalize(vmin=vmin, vmax=vmax)

    cmap = LinearSegmentedColormap.from_list(
        "similarity", ["#edf5ff", "#4589ff", "#001141"]
    )
    cmap.set_bad("white")  # diagonal

    fig, ax = plt.subplots(figsize=(n * 0.5, n * 0.5))
    im = ax.imshow(np.ma.masked_where(diag, np_array), cmap=cmap, norm=norm)

    # Arrow on the colorbar only if values above vmax are actually clipped
    extend = "max" if data_max > vmax else "neither"
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, extend=extend)
    cbar.set_label("Sequence identity")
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

    # Dark text on light cells, white text on dark cells (based on the shared scale)
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            value = np_array[i, j]
            ax.text(j, i, f"{value:.2f}", ha="center", va="center",
                    fontsize=7, color="white" if norm(value) > 0.5 else "#333333")

    ax.set_title("Sequence Identity")
    fig.tight_layout()
    fig.savefig(FIGURE_DIRECTORY / f"{name}_{denominator}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def mmseqs2_alignment(fasta_file, fasta_name, output_dir, min_seq_id, alignment_coverage, cov_mode):
    fasta = Path(fasta_file)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    out_prefix = Path(f"{output_dir}/mmseqs_out/result")
    tmp_dir = Path(f"{output_dir}/mmseqs_out/tmp")
    out_prefix.parent.mkdir(exist_ok=True)

    cmd = [
    "mmseqs", "easy-cluster",
    str(fasta), str(out_prefix), str(tmp_dir),
    "--min-seq-id", min_seq_id,
    "-c", alignment_coverage,
    "--cov-mode", cov_mode,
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

    with open(f"{output_dir}/mmseqs2_summary_{fasta_name}_{min_seq_id}_{alignment_coverage}_{cov_mode}.txt", "w") as f:
        f.write(f"Number of sequences: {n_seqs}\n")
        f.write(f"Number of clusters: {n_cluster}\n")
        f.write("Redundant clusters:\n")
        for cluster_id, members in redundant_clusters.items():
            f.write(f"Cluster {cluster_id}: {len(members)} sequences\n")
            for member in members:
                f.write(f"  - {member}\n")