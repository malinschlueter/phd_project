from src.mds1.analysis.sequence_similarity.functions import csv_to_fasta, sequence_alignment

def main():
    csv_file = "src/mds1/analysis/sequence_similarity/targets_vs_targets/target_sequences.csv"
    fasta_file = "src/mds1/analysis/sequence_similarity/targets_vs_targets/target_sequences.fasta"
    id_column = "Target"
    sequence_column = "Sequence"

    csv_to_fasta(csv_file, fasta_file, id_column, sequence_column)
    np_array = sequence_alignment(fasta_file)
    print(np_array)


if __name__ == "__main__":
    main()