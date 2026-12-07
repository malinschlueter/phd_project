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
    "mean_design_length": df["design_length"].mean(),
    "mean_target_full_length": df["target_length_full"].mean(),
    "mean_target_trimmed_length": df["target_length_trimmed"].mean(),
    }
    known_binding_count = (summary["binder_count"] + summary["non_binder_count"])

    summary["known_binding_count"] = known_binding_count
    summary["binder_percentage"] = (
        100 * summary["binder_count"] / known_binding_count
        if known_binding_count > 0
        else 0
    )
    summary["non_binder_percentage"] = (
            100 * summary["non_binder_count"] / known_binding_count
            if known_binding_count > 0
            else 0
        )
    return pd.DataFrame([summary])

def delete_file_if_exists(file_path):
    if os.path.exists(file_path):
        os.remove(file_path)
        print(f"Deleted: {file_path}")

def write_summary_to_txt(final_analysis_csv_file, final_summary_txt_file):

    with open(final_summary_txt_file, "w") as f:
        with open(final_analysis_csv_file, "r") as f:
            reader = csv.reader(f)
            next(reader)  # Skip the header
            rows = list(reader)

            total_entries = len(rows)
            binder_count = sum(1 for row in rows if row[1] == "true")
            non_binder_count = sum(1 for row in rows if row[2] == "true")

            binder_count = [float(row[1]) for row in rows]
            average_binder_length = round(sum(no_binding_info_count) / total_entries, 2) if length_designs else 0
                        

            no_binding_info_count = [float(row[3]) for row in rows]
            average_binder_length = round(sum(no_binding_info_count) / total_entries, 2) if length_designs else 0
            
            f.write(f"Total entries: {total_entries}\n")
            f.write(f"No information on binding: {no_binding_info_count}\n")
            f.write(f"Binder count: {binder_count}\n")
            f.write(f"Non-binder count: {non_binder_count}\n")

            binder_percentage = round((binder_count / (total_entries - no_binding_info_count)) * 100 if total_entries > 0 else 0, 0)
            non_binder_percentage = round((non_binder_count / (total_entries - no_binding_info_count)) * 100 if total_entries > 0 else 0, 0)
                        
            f.write(f"Binder percentage: {binder_percentage}%\n")
            f.write(f"Non-binder percentage: {non_binder_percentage}%\n")

            length_designs = [float(row[4]) for row in rows if row["binder"] != ""]
            average_binder_length = round(sum(length_designs) / len(length_designs), 2) if length_designs else 0
            
            f.write(f"Average binder length: {average_binder_length}\n")

            length_targets_full = [float(row[5]) for row in rows if row["binder"] != ""]
            average_target_full_length = round(sum(length_targets_full) / len(length_targets_full), 2) if length_targets_full else 0
            
            f.write(f"Average target full length: {average_target_full_length}\n")

            length_targets_trimmed = [float(row[6]) for row in rows if row["binder"] != ""]
            average_target_trimmed_length = round(sum(length_targets_trimmed) / len(length_targets_trimmed), 2) if length_targets_trimmed else 0
            
            f.write(f"Average target trimmed length: {average_target_trimmed_length}\n")
