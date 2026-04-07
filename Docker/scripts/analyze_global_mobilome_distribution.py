#!/usr/bin/env python
# coding: utf-8

# In[4]:


import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import logging
import os
from datetime import datetime
import argparse


# In[5]:




# In[7]:


def analyze_genomes_length_and_gc(output_folder_path, genome_directory):
    """
    Parses a directory of FASTA-formatted genomic files (.fna) to calculate 
    sequence lengths and GC content percentages in a single, highly efficient pass.
    
    This function reads each genome sequence line-by-line to minimize memory usage, 
    making it safe for directories containing hundreds of large genomic files. It 
    calculates summary statistics, saves a combined metrics table, and generates 
    visual distributions for both metrics.

    Pipeline Steps:
    1. Creates a 'genomic_analysis' directory inside the target output folder.
    2. Initializes a custom log file ('genomic_analysis.log') to track progress and errors.
    3. Scans the provided directory for all files ending in '.fna'.
    4. Iterates through each file, skipping headers ('>'), to count total bases and G/C bases.
    5. Calculates the GC percentage: (G + C) / Total Length * 100.
    6. Compiles the results into a pandas DataFrame and calculates min/max/mean/median statistics.
    7. Exports the DataFrame to a CSV file.
    8. Generates and saves two Seaborn histograms (Length Distribution & GC% Distribution).

    Arguments:
        output_folder_path (str): The base directory where the 'genomic_analysis' 
                                  results folder will be created.
        genome_directory (str): The path to the folder containing the input .fna files.

    Outputs Generated in 'genomic_analysis/':
        - genomic_analysis.log: Execution logs and error tracking.
        - genome_metrics.csv: A table containing 'Genome_File', 'Genome_Length', 
                              and 'GC_Content_Percent' for every parsed genome.
        - genome_length_distribution.png: Histogram of genome lengths with mean/median lines.
        - gc_content_distribution.png: Histogram of GC percentages with mean/median lines.
    """
    
    
    print("===== GENOMIC ANALYSIS STARTED =====")
    logging.info("===== GENOMIC ANALYSIS STARTED =====")

    try:
        # Lists to store our data
        genome_files = []
        genome_lengths = []
        gc_contents = []

        # Scan genome directory for FASTA genome files (.fna)
        for file in os.listdir(genome_directory):
            if file.endswith(".fna"):
                file_path = os.path.join(genome_directory, file)

                # Initialize counters
                genome_length = 0
                gc_count = 0 

                # Open the FASTA genome file
                with open(file_path, "r") as f:
                    for line in f:
                        if not line.startswith(">"):
                            seq = line.strip().upper()
                            genome_length += len(seq)
                            gc_count += seq.count('G') + seq.count('C')

                # Calculate GC percentage
                gc_percent = (gc_count / genome_length) * 100 if genome_length > 0 else 0

                # Store the results
                genome_files.append(file)
                genome_lengths.append(genome_length)
                gc_contents.append(gc_percent)

        # ------------------------------------------------------------------
        # Create a pandas DataFrame
        # ------------------------------------------------------------------
        genome_df = pd.DataFrame({
            "Genome_File": genome_files,
            "Genome_Length": genome_lengths,
            "GC_Content_Percent": gc_contents
        })

        # ------------------------------------------------------------------
        # Calculate statistics (Restored fully!)
        # ------------------------------------------------------------------
        min_len = genome_df["Genome_Length"].min()
        max_len = genome_df["Genome_Length"].max()
        mean_len = genome_df["Genome_Length"].mean()
        median_len = genome_df["Genome_Length"].median()
        
        min_gc = genome_df["GC_Content_Percent"].min()
        max_gc = genome_df["GC_Content_Percent"].max()
        mean_gc = genome_df["GC_Content_Percent"].mean()
        median_gc = genome_df["GC_Content_Percent"].median()

        # Identify genomes with extreme lengths
        min_genome = genome_df.loc[genome_df["Genome_Length"].idxmin()]
        max_genome = genome_df.loc[genome_df["Genome_Length"].idxmax()]
        
        # Identify genomes with extreme GC content
        min_genome_gc = genome_df.loc[genome_df["GC_Content_Percent"].idxmin()]
        max_genome_gc = genome_df.loc[genome_df["GC_Content_Percent"].idxmax()]

        # ------------------------------------------------------------------
        # Print results for user visibility
        # ------------------------------------------------------------------
        print("\n===== Genome Length Statistics =====")
        print(f"Minimum Genome Length : {min_len}")
        print(f"Maximum Genome Length : {max_len}")
        print(f"Mean Genome Length    : {mean_len:.2f}")
        print(f"Median Genome Length  : {median_len}")

        print("\nGenome with Minimum Length:")
        print(min_genome)

        print("\nGenome with Maximum Length:")
        print(max_genome)
        
        print("\n===== GC Content Statistics =====")
        print(f"Minimum GC Content : {min_gc:.2f}%")
        print(f"Maximum GC Content : {max_gc:.2f}%")
        print(f"Mean GC Content    : {mean_gc:.2f}%")
        print(f"Median GC Content  : {median_gc:.2f}%")

        # ------------------------------------------------------------------
        # Log the results (Restored fully!)
        # ------------------------------------------------------------------
        logging.info("--- Genome Length Statistics ---")
        logging.info(f"Minimum genome length: {min_len}")
        logging.info(f"Maximum genome length: {max_len}")
        logging.info(f"Mean genome length: {mean_len:.2f}")
        logging.info(f"Median genome length: {median_len}")
        logging.info(f"Genome with minimum length: {min_genome['Genome_File']}")
        logging.info(f"Genome with maximum length: {max_genome['Genome_File']}")
        
        logging.info("--- GC Content Statistics ---")
        logging.info(f"Minimum GC Content: {min_gc:.2f}%")
        logging.info(f"Maximum GC Content: {max_gc:.2f}%")
        logging.info(f"Mean GC Content: {mean_gc:.2f}%")
        logging.info(f"Median GC Content: {median_gc:.2f}%")
        logging.info(f"Genome with minimum GC: {min_genome_gc['Genome_File']}")
        logging.info(f"Genome with maximum GC: {max_genome_gc['Genome_File']}")

        # ------------------------------------------------------------------
        # Save genome length & GC table
        # ------------------------------------------------------------------
        genome_data_file = os.path.join(output_folder_path, "genome_metrics.csv")
        genome_df.to_csv(genome_data_file, index=False)
        logging.info(f"Genome metrics table saved: {genome_data_file}")

        # ------------------------------------------------------------------
        # Plot 1: Genome Length Distribution
        # ------------------------------------------------------------------
        sns.set(style="whitegrid")
        plt.figure(figsize=(10,6))
        
        sns.histplot(genome_df["Genome_Length"], bins=30, color="skyblue", edgecolor="black")
        plt.axvline(mean_len, color="red", linestyle="--", linewidth=2, label=f"Mean: {mean_len:.0f}")
        plt.axvline(median_len, color="green", linestyle="-.", linewidth=2, label=f"Median: {median_len:.0f}")
        
        plt.xlabel("Genome Length (bp)", fontsize=14, fontweight="bold")
        plt.ylabel("Frequency", fontsize=14, fontweight="bold")
        plt.title("Genome Length Distribution", fontsize=16, fontweight="bold")
        plt.legend()
        plt.tight_layout()
        
        plot_file_len = os.path.join(output_folder_path, "genome_length_distribution.png")
        plt.savefig(plot_file_len, dpi=300)
        plt.close()

        # ------------------------------------------------------------------
        # Plot 2: GC Content Distribution
        # ------------------------------------------------------------------
        plt.figure(figsize=(10,6))
        
        sns.histplot(genome_df["GC_Content_Percent"], bins=30, color="lightgreen", edgecolor="black")
        plt.axvline(mean_gc, color="red", linestyle="--", linewidth=2, label=f"Mean: {mean_gc:.2f}%")
        plt.axvline(median_gc, color="darkgreen", linestyle="-.", linewidth=2, label=f"Median: {median_gc:.2f}%")
        
        plt.xlabel("GC Content (%)", fontsize=14, fontweight="bold")
        plt.ylabel("Frequency", fontsize=14, fontweight="bold")
        plt.title("GC Content Distribution", fontsize=16, fontweight="bold")
        plt.legend()
        plt.tight_layout()
        
        plot_file_gc = os.path.join(output_folder_path, "gc_content_distribution.png")
        plt.savefig(plot_file_gc, dpi=300)
        plt.close()
        
        logging.info("Both distribution plots saved successfully.")

    except Exception as e:
        logging.error(f"ERROR during genomic analysis: {e}")
        print("Error occurred. Check global_mobilome_analysis.log for details.")

def plot_global_risk_distribution(input_file, output_path):
    """
    Generates a stacked bar plot showing country-wise distribution of threat categories.

    Steps:
    1. Loads metadata CSV
    2. Groups data by country and threat category
    3. Generates stacked bar plot
    4. Saves the figure

    Args:
        input_file (str): Path to metadata CSV
        output_path (str): Path to save the plot
    """


    logging.info("===== START: Global Risk Distribution Plot =====")
    try:
        # =====================================================
        # STEP 1: Load metadata
        # =====================================================
        logging.info(f"Reading input file: {input_file}")
        meta = pd.read_csv(input_file)

        logging.info(f"Data loaded successfully | Shape: {meta.shape}")
        logging.info(f"Columns: {list(meta.columns)}")

        # =====================================================
        # STEP 2: Prepare data
        # =====================================================
        logging.info("Grouping data by country and threat category")

        risk_by_country = meta.groupby(
            ['country_clean', 'Threat_Category']
        ).size().unstack(fill_value=0)

        logging.info(f"Grouped data shape: {risk_by_country.shape}")
        logging.info(f"Countries: {risk_by_country.shape[0]}")
        logging.info(f"Threat categories: {list(risk_by_country.columns)}")

        # =====================================================
        # STEP 3: Plot
        # =====================================================
        logging.info("Creating plot")

        plt.style.use("seaborn-v0_8-whitegrid")
        fig, ax = plt.subplots(figsize=(10, 6))

        risk_by_country.plot(
            kind='bar',
            stacked=True,
            ax=ax,
            color=['#3498db', '#f39c12', '#e74c3c']
        )

        plt.title("Global Distribution of High-Risk Mobilomes", fontsize=14, weight='bold')
        plt.ylabel("Number of Strains", fontsize=12, weight='bold')
        plt.xlabel("Country", fontsize=14, weight='bold')

        plt.legend(title="Threat Category")
        plt.xticks(rotation=45, weight='bold')

        plt.tight_layout()

        # =====================================================
        # STEP 4: Save plot
        # =====================================================
        plot_file = os.path.join(output_path, "Global_Risk_Distribution.png")
        plt.savefig(plot_file, dpi=300)
        logging.info(f"Plot saved successfully → {output_path}")

        plt.show()
        plt.close()

        logging.info("===== END: Global Risk Distribution Plot =====")

    except Exception as e:
        logging.error(f"ERROR in plot_global_risk_distribution: {e}", exc_info=True)
        print("Error occurred. Check log file for details.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Genome Analysis Pipeline")

    parser.add_argument("--output", required=True, help="Output folder")
    parser.add_argument("--genomes", required=True, help="Genome directory")
    parser.add_argument("--risk", required=True, help="Risk CSV file")

    args = parser.parse_args()

    os.makedirs(args.output, exist_ok=True)

    logging.basicConfig(
        filename=os.path.join(args.output, "global_mobilome_analysis.log"),
        level=logging.INFO,
        format="%(asctime)s - %(levelname)s - %(message)s"
    )

    analyze_genomes_length_and_gc(args.output, args.genomes)
    plot_global_risk_distribution(args.risk, args.output)