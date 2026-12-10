from pathlib import Path
import pandas as pd
from mds1.data_extraction.functions import analyze_data, delete_file_if_exists, df_to_csv

# This script combines the normalized datasets from all sources into one big csv file.
# The same analysis done on the single datasets is also performed on the new and bigger one.
# The analysis results are not just copied like the data to account for two sources to have the same target among their data.
# In the analysis these two would be combined.

sources = ["Watson_et_al_2023", "Cotet_et_al_2025", "Pacesa_et_al_2025", "Sgrignani_et_al_2025"]
output_folder = "src/mds1/data_extraction/all_sources/data/"
final_data_csv_file = output_folder + "mds1_dataset_all_sources.csv"
final_analysis_csv_file = output_folder + "mds1_analysis_all_sources.csv"

# make sure csv files and txt files are deleted before writing new data
delete_file_if_exists(final_data_csv_file)
delete_file_if_exists(final_analysis_csv_file)  
content = []

for source in sources:
    source_lower = source.lower()
    path = f"src/mds1/data_extraction/{source}/data/mds1_dataset_{source_lower}.csv"

    content.append(pd.read_csv(path, dtype={"binder": "string"}))

combined_df = pd.concat(content, ignore_index=True)
analysis = analyze_data(combined_df)

df_to_csv(combined_df, final_data_csv_file)
df_to_csv(analysis, final_analysis_csv_file)