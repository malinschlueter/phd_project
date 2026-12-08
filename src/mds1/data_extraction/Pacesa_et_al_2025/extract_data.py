import pandas as pd
from mds1.data_extraction.Pacesa_et_al_2025.functions import add_cbago_target_sequence_trimmed
from mds1.data_extraction.functions import delete_file_if_exists, normalize_data, df_to_csv, analyze_data

data_folder = "src/mds1/data/Pacesa_et_al_2025/"
csv_file_cotet = data_folder + "all_submissions.csv"
csv_file_overath = data_folder + "final_dataset.csv"

output_folder = "src/mds1/data_extraction/Pacesa_et_al_2025/data/"
final_data_csv_file = output_folder + "mds1_dataset_pacesa_et_al_2025.csv"
final_analysis_csv_file = output_folder + "mds1_analysis_pacesa_et_al_2025.csv"

# make sure csv files and txt files are deleted before writing new data
delete_file_if_exists(final_data_csv_file)
delete_file_if_exists(final_analysis_csv_file)  

# Data from Pacesa et al (2025) is already written to one big csv file. 
# It just needs formating via the normalized_df function, therfor it´s turned into a dataframe
df = pd.read_csv("src/mds1/data/Pacesa_et_al_2025/SupplementaryTable1.csv")

normalized_df = normalize_data(
    df = df, 
    source = "Pacesa_et_al_2025",
    column_design_name = "DesignName",
    column_design_sequence = "Sequence",
    column_target_name = "Target",
    column_binding = "Binding"
    )

# for cbago two sequences from the same protein were used in the design process.
# add_cbago_target_sequence_trimmed function adds the correct trimmed target sequence to the dataframe based on the design number
normalized_df = add_cbago_target_sequence_trimmed(normalized_df)

# analyze data per target (one row per target) and write to a separate csv file
analysis = analyze_data(normalized_df)

df_to_csv(normalized_df, final_data_csv_file)
df_to_csv(analysis, final_analysis_csv_file)