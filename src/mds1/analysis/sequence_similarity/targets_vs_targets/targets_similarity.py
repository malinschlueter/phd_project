from mds1.analysis.sequence_similarity.functions import csv_to_fasta, sequence_alignment, heatmap
from toolbox.colors import COLOR_PALETTE_BLUE_GREY

def main():
    csv_file = "src/mds1/analysis/sequence_similarity/targets_vs_targets/target_sequences.csv"
    fasta_file = "src/mds1/analysis/sequence_similarity/targets_vs_targets/target_sequences.fasta"
    id_column = "Target"
    sequence_column = "Sequence"

    csv_to_fasta(csv_file, fasta_file, id_column, sequence_column)
    np_array, ids = sequence_alignment(fasta_file)
    heatmap(ids, np_array)


if __name__ == "__main__":
    main()