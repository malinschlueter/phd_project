from mds1.data_extraction.Watson_et_al_2023.constants import TARGETS
from mds1.data_extraction.functions import normalize_target_name
import re
import pandas as pd

def add_design_sequences(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy().reset_index(drop=True)

    df["design_sequence"] = pd.NA
    df["design_length"] = pd.NA
    df["number"] = pd.to_numeric(
        df["design_name"].str.extract(r"(\d+)$")[0],
        errors="coerce",
    )

    for target in TARGETS:
        normalized_target = normalize_target_name(target)
        file_name = (
            "src/mds1/data/Watson_et_al_2023/fasta_files/"
            f"{target}.fasta"
        )

        records = {}
        lines = [
            line.strip()
            for line in open(file_name, "r")
            if line.strip()
        ]

        for i in range(0, len(lines), 2):
            match = re.search(r"(\d+)$", lines[i])
            if match:
                sequence = lines[i + 1]
                records[int(match.group(1))] = (
                    sequence,
                    len(sequence),
                )

        mask = df["target_name"] == normalized_target
        for index in df.index[mask]:
            number = df.at[index, "number"]
            if number in records:
                sequence, length = records[int(number)]
                df.at[index, "design_sequence"] = sequence
                df.at[index, "design_length"] = length

    df = df.drop(columns="number")
    return df