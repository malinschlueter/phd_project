from mds1.analysis.sequence_similarity.functions import csv_to_fasta, sequence_alignment, heatmap, mmseqs2_alignment

def main():
    output_dir = "src/mds1/analysis/sequence_similarity/targets_vs_targets"
    csv_file = f"{output_dir}/target_sequences.csv"
    fasta_file = f"{output_dir}/target_sequences.fasta"
    id_column = "Target"
    sequence_column = "Sequence"

    csv_to_fasta(csv_file, fasta_file, id_column, sequence_column)
    np_array, ids = sequence_alignment(fasta_file)
    heatmap(ids, np_array, "targets_vs_targets_similarity_heatmap")
    mmseqs2_alignment(fasta_file, output_dir)


if __name__ == "__main__":
    main()