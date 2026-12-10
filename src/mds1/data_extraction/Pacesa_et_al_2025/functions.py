from mds1.data_extraction.constants import TRIMMED_TARGET_SEQUENCES
from mds1.data_extraction.functions import normalize_target_name
import csv
import re

def add_cbago_target_sequence_trimmed(df):

    with open (TRIMMED_TARGET_SEQUENCES, "r") as file:
        trimmed_target_sequences = {row["Target"]: row["Sequence"] for row in csv.DictReader(file)}

    for index, row in df.iterrows():
        if str(row["target_name"]).lower() == "cbago":
            match = re.search(r"(\d+)$", str(row["design_name"]))

            if match:
                design_number = int(match.group(1))

                if design_number < 9:
                    target = "CbAgo_1"
                else:
                    target = "CbAgo_2"

                df.at[index, "target_sequence_trimmed"] = trimmed_target_sequences.get(target, "")
                df.at[index, "target_length_trimmed"] = len(df.at[index, "target_sequence_trimmed"])
                df.at[index, "target_name"] = normalize_target_name(target)

    return df