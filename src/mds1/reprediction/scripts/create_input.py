import pandas as pd
import json

csv_file = "src/mds1/data_extraction/all_sources/data/mds1_dataset_all_sources.csv"
output_path = "src/mds1/external/de_novo_binder_scoring/input"
df = pd.read_csv(csv_file)

unique_targets = df["target_name"].unique()

for target in unique_targets:
    content = []
    for _, row in df.iterrows():
        if row.get("target_name") == target:
            content.append({
                "binder_id": row.get("design_name", ""),
                "binder_chain": "A",
                "target_id": row.get("target_name", ""),
                "A_seq": row.get("design_sequence", ""),
                "target_chains": json.dumps(["B"]),
                "msa_info": json.dumps(["A:run_msa", "B:run_msa"]),
                "target_subchain_B_seq": row.get("target_sequence_trimmed", ""),
                "source": row.get("source", ""),
            })
    pd.DataFrame(content).to_csv(f"{output_path}/{target}.csv", index=False,)    

    
