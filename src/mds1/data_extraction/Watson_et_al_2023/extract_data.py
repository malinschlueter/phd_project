import pandas as pd
from mds1.data_extraction.functions import delete_file_if_exists, normalize_data, df_to_csv, analyze_data
from mds1.data_extraction.Watson_et_al_2023.constants import TARGETS
from mds1.data_extraction.Watson_et_al_2023.functions import add_design_sequences

data_folder = "src/mds1/data/Watson_et_al_2023/"
csv_file_cotet = data_folder + "all_submissions.csv"
csv_file_overath = data_folder + "final_dataset.csv"

output_folder = "src/mds1/data_extraction/Watson_et_al_2023/data/"
final_data_csv_file = output_folder + "mds1_dataset_watson_et_al_2023.csv"
final_analysis_csv_file = output_folder + "mds1_analysis_watson_et_al_2023.csv"

# make sure csv files and txt files are deleted before writing new data
delete_file_if_exists(final_data_csv_file)
delete_file_if_exists(final_analysis_csv_file)  

normalized_data = []

for target in TARGETS:
    file_name = TARGETS[target]
    df_target = pd.read_csv(file_name)

    normalized_df = normalize_data(
        df = df_target, 
        source = "Watson_et_al_2023",
        column_design_name = "AF2_prediction",
        column_design_sequence = "not_included_in_csv", # the design sequence is not included in the csv files, it´s later added
        column_target_name = "not_included_in_csv", # the target name is not included in the csv files, it´s later added
        column_binding = "Binder",
        target = target
        )
    normalized_data.append(normalized_df)

normalized_df = pd.concat(normalized_data)
normalized_df = add_design_sequences(normalized_df)

# analyze data per target (one row per target) and write to a separate csv file
analysis = analyze_data(normalized_df)

df_to_csv(normalized_df, final_data_csv_file)
df_to_csv(analysis, final_analysis_csv_file)