from mds1.data_extraction.Cotet_et_al_2025.functions import extract_from_cotet_et_al_2025, extract_from_overath_et_al_2025, combine_data
from mds1.data_extraction.functions import write_summary_to_txt, delete_file_if_exists, normalize_data, df_to_csv, analyze_data

data_folder = "src/mds1/data/Cotet_et_al_2025/"
csv_file_cotet = data_folder + "all_submissions.csv"
csv_file_overath = data_folder + "final_dataset.csv"

output_folder = "src/mds1/data_extraction/Cotet_et_al_2025/data/"
final_data_csv_file = output_folder + "mds1_dataset_cotet_et_al_2025.csv"
final_analysis_csv_file = output_folder + "mds1_analysis_cotet_et_al_2025.csv"
final_summary_txt_file = output_folder + "mds1_summary_cotet_et_al_2025.txt"

# make sure csv files and txt files are deleted before writing new data
delete_file_if_exists(final_data_csv_file)
delete_file_if_exists(final_analysis_csv_file)  
delete_file_if_exists(final_summary_txt_file)

# this script extracts all designs from the Cotet et al (2025) paper, that were used by Overath et al (2025) 
# final_dataset.csv is the dataset that was used for the analysis in Overath et al (2025)
data_overath = extract_from_overath_et_al_2025(csv_file_overath)


# this script extracts all de novo designs from the Cotet et al (2025) paper
# all_submissions.csv is the dataset that contains all designs from the Cotet et al (2025) paper
data_cotet = extract_from_cotet_et_al_2025(csv_file_cotet)

# data from Cotet et al (2025) and Overath et al (2025) needs to be merged 
# Cotet et al (2025) provides the name and sequence of the designs
# Overath et al (2025) provides the distinction between binders and non-binders
df = combine_data(data_cotet, data_overath)


normalized_df = normalize_data(
    df = df, 
    source = "Cotet_et_al_2025",
    column_design_name = "binder_id",
    column_design_sequence = "A_seq",
    column_target_name = "target_id",
    column_binding = "binder"
    )

analysis = analyze_data(normalized_df)

df_to_csv(normalized_df, final_data_csv_file)
df_to_csv(analysis, final_analysis_csv_file)

write_summary_to_txt(final_analysis_csv_file, final_summary_txt_file)