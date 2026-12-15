from mds1.analysis.sequence_similarity.functions import mmseqs2_similarity, heatmap, mmseqs2_alignment, dataframe_to_fasta
import pandas as pd
import numpy as np

def main():
    output_dir = "src/mds1/analysis/sequence_similarity/design_vs_design/output"
    id_column = "design_name"
    sequence_column = "design_sequence"
    
    denominator = "longer"
    e_value_cutoff = "1e3"

    data_folder = "src/mds1/data_extraction/all_sources/data/"
    csv_file = data_folder + "mds1_dataset_all_sources.csv"

    df = pd.read_csv(csv_file)
    targets = df["target_name"].drop_duplicates()


    # Pass 1: compute all similarity matrices
    results = {}
    for target in targets:
        fasta_file = f"src/mds1/analysis/sequence_similarity/design_vs_design/fasta_files/{target}.fasta"

        target_df = df[df["target_name"] == target]
        dataframe_to_fasta(target_df, fasta_file, id_column, sequence_column)

        results[target] = mmseqs2_similarity(fasta_file, output_dir, denominator)

    # Global color range across all targets (off-diagonal only)
    all_off_diag = np.concatenate([sim[~np.eye(len(ids), dtype=bool)] for sim, ids in results.values()])
    vmin, vmax = float(all_off_diag.min()), float(all_off_diag.max())

    # Pass 2: plot and cluster
    min_seq_id = ["0.3", "0.5", "0.8", "0.9"]
    alignment_coverage = "0.8"
    cov_mode = "0"
    for target, (sim, ids) in results.items():
        fasta_file = f"src/mds1/analysis/sequence_similarity/design_vs_design/fasta_files/{target}.fasta"
        heatmap(ids, sim, f"similarity_heatmap_{target}", vmin=vmin, vmax=vmax, denominator=denominator)
        for id in min_seq_id:
            mmseqs2_alignment(fasta_file, target, output_dir, id, alignment_coverage, cov_mode)

if __name__ == "__main__":
    main()