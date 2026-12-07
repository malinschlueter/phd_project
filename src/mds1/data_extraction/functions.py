from mds1.data_extraction.constants import FULL_TARGET_SEQUENCES, TRIMMED_TARGET_SEQUENCES
import csv
import re
import pandas as pd

def normalize_binding_data(binding):
    if pd.isna(binding) or binding == "":
        return "unknown"
    if str(binding).strip() in {"1", "true"}:
        return "true"
    if str(binding).strip() in {"0", "false"}:
        return "false"

    return str(binding).lower()

def normalize_target_name(target_name):
    if pd.isna(target_name):
        return ""
    
    target_name = str(target_name).lower()
    target_name = re.sub(r"[^a-z0-9]", "", target_name)
    return target_name

def normalize_data(df: pd.DataFrame, source: str, column_design_name: str, column_design_sequence: str, column_target_name: str, column_binding: str) -> pd.DataFrame:

    with open (FULL_TARGET_SEQUENCES, "r") as file:
        full_target_sequences = {row["Target"]: row["Sequence"] for row in csv.DictReader(file)}
    with open (TRIMMED_TARGET_SEQUENCES, "r") as file:
        trimmed_target_sequences = {row["Target"]: row["Sequence"] for row in csv.DictReader(file)}

    normalized_rows = []

    for _, row in df.iterrows():
        design_sequence = row.get(column_design_sequence, "")
        target_sequence_full = full_target_sequences.get(row.get(column_target_name, ""), "")
        target_sequence_trimmed = trimmed_target_sequences.get(row.get(column_target_name, ""), "")
        binding = normalize_binding_data(row.get(column_binding, ""))

        normalized_rows.append({
            "source": source,
            "design_name": row.get(column_design_name, ""),
            "design_sequence": design_sequence,
            "target_name": normalize_target_name(row.get(column_target_name, "")),
            "target_sequence_full": target_sequence_full,
            "target_sequence_trimmed": target_sequence_trimmed,
            "design_length": len(design_sequence),
            "target_length_full": len(target_sequence_full),
            "target_length_trimmed": len(target_sequence_trimmed),
            "binder": binding,
        })
    
    return pd.DataFrame(normalized_rows)
  

def df_to_csv(df: pd.DataFrame, output_file: str):
    df.to_csv(output_file, index=False)