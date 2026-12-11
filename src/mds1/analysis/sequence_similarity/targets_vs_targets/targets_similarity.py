from mds1.analysis.sequence_similarity.functions import sequence_alignment, heatmap, mmseqs2_alignment, dataframe_to_fasta
import pandas as pd
import numpy as np

def main():
    output_dir = "src/mds1/analysis/sequence_similarity/targets_vs_targets/output/"
    id_column = "Target"
    sequence_column = "Sequence"
    data_folder = "src/mds1/data/targets/"
    denominator = "paired"

    # Pass 1: compute all similarity matrices
    results = {}
    name_input_file = ["target_sequences_trimmed", "target_sequences"]

    for name in name_input_file:
        
        csv_file = data_folder + f"{name}.csv"
        fasta_file = data_folder + name + ".fasta"

        df = pd.read_csv(csv_file)
        dataframe_to_fasta(df, fasta_file, id_column, sequence_column)
        results[name] = sequence_alignment(fasta_file, denominator) 

    # Global color range across all targets (off-diagonal only)
    all_off_diag = np.concatenate([sim[~np.eye(len(ids), dtype=bool)] for sim, ids in results.values()])
    vmin, vmax = float(all_off_diag.min()), float(all_off_diag.max())

    # Pass 2: plot and cluster
    min_seq_id = "0.3"
    alignment_coverage = "0.8"
    cov_mode = "1"

    for name, (sim, ids) in results.items():
        fasta_file = data_folder + name + ".fasta"
        heatmap(ids, sim, f"similarity_heatmap_{name}", vmin=vmin, vmax=vmax, denominator= denominator)
        mmseqs2_alignment(fasta_file, name, output_dir, min_seq_id, alignment_coverage, cov_mode)

if __name__ == "__main__":
    main()