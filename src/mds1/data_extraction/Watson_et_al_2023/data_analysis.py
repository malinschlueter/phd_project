import csv 
from constants_rf_diffusion import TARGETS_RFDIFFUSION

'''
'''

input_folder = "01_MDS/MDS1/data/Watson_et_al_2023"

with open("01_MDS/MDS1/statistical_analysis/Watson_et_al_2023/data_analysis_summary_percentages.csv", "w", newline="") as summary_file:
    csv_writer_percentages = csv.writer(summary_file)
    csv_writer_percentages.writerow(["target", "total_entries", "binder_percentage", "non_binder_percentage"])
    with open("01_MDS/MDS1/statistical_analysis/Watson_et_al_2023/data_analysis_summary.csv", "w", newline="") as summary_file:
        csv_writer_whole_numbers = csv.writer(summary_file)
        csv_writer_whole_numbers.writerow(["target", "total_entries", "binder_count", "non_binder_count"])
        for target in TARGETS_RFDIFFUSION:
            with open(f"{input_folder}/{target}.csv", "r") as file:
                csv_reader = csv.reader(file)
                header = next(csv_reader)
                rows = list(csv_reader)
            total_entries = len(rows)
            
            binder_count = sum(1 for row in rows if row[6] == "True")
            non_binder_count = sum(1 for row in rows if row[6] == "False")

            binder_percentage = round((binder_count / total_entries) * 100 if total_entries > 0 else 0, 0)
            non_binder_percentage = round((non_binder_count / total_entries) * 100 if total_entries > 0 else 0, 0)

            if not binder_count+non_binder_count == total_entries:
                print(f"Warning: Counts do not add up for target {target}. Total entries: {total_entries}, Binder count: {binder_count}, Non-binder count: {non_binder_count}")
                continue
            csv_writer_whole_numbers.writerow([target, total_entries, binder_count, non_binder_count])
            csv_writer_percentages.writerow([target, total_entries, binder_percentage, non_binder_percentage])