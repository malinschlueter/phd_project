from mds1.analysis.sequence_similarity.functions import csv_to_fasta, sequence_alignment, heatmap, mmseqs2_alignment

def main():
    output_dir = "src/mds1/analysis/sequence_similarity/targets_vs_targets"
    id_column = "Target"
    sequence_column = "Sequence"
    
    name_input_file = ["target_sequences_trimmed", "target_sequences"]
    for name in name_input_file:

        data_folder = "src/mds1/data/targets/"
        csv_file = data_folder + f"{name}.csv"
        fasta_file = data_folder + f"{name}.fasta"

        csv_to_fasta(csv_file, fasta_file, id_column, sequence_column, output_dir)
        np_array, ids = sequence_alignment(fasta_file, output_dir)
        heatmap(ids, np_array, f"targets_vs_targets_similarity_heatmap_{name}")
        mmseqs2_alignment(fasta_file, output_dir)


if __name__ == "__main__":
    main()