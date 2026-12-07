from mds1.data_extraction.Cotet_et_al_2025.functions import extract_from_cotet_et_al_2025, extract_from_overath_et_al_2025, combine_data
from mds1.data_extraction.functions import normalize_data, df_to_csv

data_folder = "src/mds1/data/Cotet_et_al_2025/"
csv_file_cotet = data_folder + "all_submissions.csv"
csv_file_overath = data_folder + "final_dataset.csv"

output_folder = "src/mds1/data_extraction/Cotet_et_al_2025/data/"
final_csv_file = output_folder + "mds1_dataset_cotet_et_al_2025.csv"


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

df_to_csv(normalized_df, final_csv_file)