import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

FIGURE_DIRECTORY = Path("~/Sciebo/ObsidianVault/figures/01_MDS/MDS1/analysis/sequence_similarity").expanduser()
FIGURE_DIRECTORY.mkdir(parents=True, exist_ok=True)


def dataframe_to_fasta(df: pd.DataFrame, fasta_file: str | Path, id_column: str, sequence_column: str) -> None:
    fasta_path = Path(fasta_file)
    fasta_path.parent.mkdir(parents=True, exist_ok=True)

    missing_columns = {id_column, sequence_column} - set(df.columns)
    if missing_columns:
        raise ValueError(f"Missing columns: {', '.join(sorted(missing_columns))}")

    with fasta_path.open("w", encoding="utf-8") as output:
        for _, row in df.iterrows():
            target = str(row[id_column]).strip()
            sequence = str(row[sequence_column]).strip()

            if not target or target.lower() == "nan":
                raise ValueError("A row has an empty ID value")
            if not sequence or sequence.lower() == "nan":
                raise ValueError("A row has an empty sequence value")

            output.write(f">{target}\n{sequence}\n")


def fasta_ids(fasta_file: str | Path) -> list[str]:
    # MMseqs2 uses the first word of the header as the sequence ID
    with open(fasta_file, encoding="utf-8") as f:
        return [line[1:].split()[0] for line in f if line.startswith(">")]


def mmseqs2_similarity(fasta_file, output_dir, denominator="shorter", e_value_cutoff="1e3"):
    # All-vs-all MMseqs2 search -> symmetric identity matrix (0 to 1) and the sequence ids.
    # denominator: "aligned" (aligned length, ignores coverage),
    #              "shorter" (length of the shorter sequence),
    #              "longer"  (length of the longer sequence)
    fasta = Path(fasta_file)
    ids = fasta_ids(fasta)
    n = len(ids)

    work_dir = Path(output_dir) / "mmseqs_search" / fasta.stem
    work_dir.mkdir(parents=True, exist_ok=True)
    result = work_dir / "result.m8"

    columns = ["query", "target", "fident", "alnlen", "qlen", "tlen", "qcov", "tcov", "evalue", "bits"]
    cmd = [
        "mmseqs", "easy-search",
        str(fasta), str(fasta), str(result), str(work_dir / "tmp"),
        "--format-output", ",".join(columns),
        "-e", e_value_cutoff,                      # report weak hits too
        "--exhaustive-search", "1",       # skip prefilter, align all pairs (fine for small sets)
    ]
    subprocess.run(cmd, check=True)

    df = pd.read_csv(result, sep="\t", names=columns)

    # MMseqs2 fident is already the fraction of identical residues
    # in the aligned region. It is between 0 and 1.
    if denominator == "aligned":
        df["identity"] = df["fident"]

    elif denominator == "shorter":
        df["identity"] = (
            df["fident"]
            * df["alnlen"]
            / np.minimum(df["qlen"], df["tlen"])
        )

    elif denominator == "longer":
        df["identity"] = (
            df["fident"]
            * df["alnlen"]
            / np.maximum(df["qlen"], df["tlen"])
        )

    else:
        raise ValueError(
            "denominator must be 'aligned', 'shorter' or 'longer'"
        )

    df["identity"] = df["identity"].clip(lower=0.0, upper=1.0)


    # Build a symmetric matrix; pairs without a hit have no detectable similarity -> 0
    index = {seq_id: i for i, seq_id in enumerate(ids)}
    sim = np.zeros((n, n))
    for q, t, value in zip(df["query"], df["target"], df["identity"]):
        if q == t:
            continue
        i, j = index[q], index[t]
        sim[i, j] = sim[j, i] = max(sim[i, j], value)
    np.fill_diagonal(sim, 1.0)

    return sim, ids


def heatmap(ids, np_array, name, vmin=0.0, vmax=1.0, denominator="shorter"):
    # unchanged from your version
    n = len(ids)
    diag = np.eye(n, dtype=bool)

    off_diag = np_array[~diag]
    data_max = float(np.max(off_diag))
    vmin = float(np.min(off_diag)) if vmin is None else vmin
    vmax = data_max if vmax is None else vmax

    norm = plt.Normalize(vmin=vmin, vmax=vmax)

    cmap = LinearSegmentedColormap.from_list("similarity", ["#edf5ff", "#4589ff", "#001141"])
    cmap.set_bad("white")  # diagonal

    fig, ax = plt.subplots(figsize=(n * 0.5, n * 0.5))
    im = ax.imshow(np.ma.masked_where(diag, np_array), cmap=cmap, norm=norm)

    extend = "max" if data_max > vmax else "neither"
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, extend=extend)
    cbar.set_label("Sequence identity")
    cbar.outline.set_visible(False)

    ax.set_xticks(range(n), labels=ids, rotation=45, ha="right", rotation_mode="anchor")
    ax.set_yticks(range(n), labels=ids)

    ax.set_xticks(np.arange(-0.5, n), minor=True)
    ax.set_yticks(np.arange(-0.5, n), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.5)
    ax.tick_params(which="both", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)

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
    output_dir = output_dir + "/" + min_seq_id
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    out_prefix = output_dir / "mmseqs_out" / f"result_{fasta_name}"
    tmp_dir = output_dir / "mmseqs_out" / f"tmp_{fasta_name}"
    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    cmd = [
        "mmseqs", "easy-cluster",
        str(fasta), str(out_prefix), str(tmp_dir),
        "--min-seq-id", str(min_seq_id),
        "-c", str(alignment_coverage),
        "--cov-mode", str(cov_mode),
    ]
    subprocess.run(cmd, check=True)

    clusters = pd.read_csv(f"{out_prefix}_cluster.tsv", sep="\t", header=None, names=["cluster", "seq"])

    n_seqs = len(fasta_ids(fasta))
    n_cluster = clusters["cluster"].nunique()
    redundant_clusters = (
        clusters.groupby("cluster")["seq"]
        .apply(list)
        .loc[lambda members: members.map(len) > 1]
    )

    summary = output_dir / f"mmseqs2_summary_{fasta_name}_{min_seq_id}_{alignment_coverage}_{cov_mode}.txt"
    with open(summary, "w") as f:
        f.write(f"Number of sequences: {n_seqs}\n")
        f.write(f"Number of clusters: {n_cluster}\n")
        f.write("Redundant clusters:\n")
        for cluster_id, members in redundant_clusters.items():
            f.write(f"Cluster {cluster_id}: {len(members)} sequences\n")
            for member in members:
                f.write(f"  - {member}\n")