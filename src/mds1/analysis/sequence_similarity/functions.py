import csv
from pathlib import Path
import csv
import numpy as np
from Bio import SeqIO, Align


def csv_to_fasta(csv_file, fasta_file, id_column, sequence_column):
    csv_path = Path(csv_file)
    fasta_path = Path(fasta_file)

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

def sequence_alignment(fasta_file):

    # takes a fasta file as input
    # returns a similarity matrix

    records = list(SeqIO.parse(fasta_file, "fasta"))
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

    return sim