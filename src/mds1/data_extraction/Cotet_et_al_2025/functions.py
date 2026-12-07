import pandas as pd

def extract_from_overath_et_al_2025(csv_file_overath):

    overath = pd.read_csv(csv_file_overath)
    adaptyv = overath[overath["source"].fillna("").str.lower().str.contains("adaptyv")].copy()

    return adaptyv

def extract_from_cotet_et_al_2025(csv_file_cotet):

    cotet = pd.read_csv(csv_file_cotet)

    # Filter rows containing "novo" in design_category
    de_novo_submissions = cotet[
        cotet["design_category"]
        .fillna("")
        .str.lower()
        .str.contains("novo")
    ].copy()

    return de_novo_submissions

def combine_data(data_cotet, data_overath):

    de_novo_context = data_cotet[["sequence", "design_category"]].copy()
    de_novo_context["is_de_novo"] = de_novo_context["design_category"] == "De novo"

    merged = data_overath.merge(
        de_novo_context,
        left_on="A_seq",
        right_on="sequence",
        how="inner",
    )

    return merged



