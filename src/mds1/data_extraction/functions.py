from mds1.data_extraction.constants import FULL_TARGET_SEQUENCES, TRIMMED_TARGET_SEQUENCES
import csv
import os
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
    
    # this script only works with per target files as input (one data frame per target)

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
    df.to_csv(output_file, index=False, mode="a")



def analyze_data(df: pd.DataFrame,):
    
    # this script only works with per target files as input (one data frame per target)

    binding = df["binder"]

    summary = {
    "total_entries": len(df),
    "binder_count": binding.eq("true").sum(),
    "non_binder_count": binding.eq("false").sum(),
    "no_binding_info_count": binding.eq("").sum() + binding.isna().sum(),
    "mean_design_length": round(df["design_length"].mean(), 0),
    "mean_target_full_length": round(df["target_length_full"].mean(), 0),
    "mean_target_trimmed_length": round(df["target_length_trimmed"].mean(), 0),
    }
    known_binding_count = (summary["binder_count"] + summary["non_binder_count"])

    summary["binder_percentage"] = f"{round(
        100 * summary["binder_count"] / known_binding_count
        if known_binding_count > 0
        else 0, 0)} %"
    summary["non_binder_percentage"] = f"{round(
            100 * summary["non_binder_count"] / known_binding_count
            if known_binding_count > 0
            else 0, 0)} %"
    return pd.DataFrame([summary])

def delete_file_if_exists(file_path):
    if os.path.exists(file_path):
        os.remove(file_path)
        print(f"Deleted: {file_path}")

