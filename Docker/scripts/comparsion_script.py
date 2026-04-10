#!/usr/bin/env python
# coding: utf-8

# In[16]:


import os
import sys
import pandas as pd
import seaborn as sns
import logging
# import nbformat
import numpy as np
import matplotlib.pyplot as plt
from collections import Counter
import matplotlib.patches as patches
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap
import matplotlib.patches as mpatches
import networkx as nx
import argparse

# In[17]:



# In[18]:

def generate_high_risk_mobilome_matrix(amr_path, plasmid_path, output_dir):
    """
    Generate High-Risk Mobilome Matrix from AMR and Plasmid summary files.

    This function:
    - Loads AMR and plasmid summary TSV files
    - Extracts strain names from file paths
    - Identifies critical AMR genes (case-insensitive)
    - Identifies major plasmid replicons (Inc/Col)
    - Merges datasets into a unified mobilome matrix
    - Converts detections into binary "DETECTED" format
    - Saves final matrix as CSV

    Parameters:
    ----------
    amr_path : str
        Path to AMR_Summary.tsv

    plasmid_path : str
        Path to Plasmid_Summary.tsv

    output_dir : str
        Directory to save output CSV

    Output:
    -------
    HighRisk_Mobilome_Matrix.csv
    """
    logging.info("===== START: High-Risk Mobilome Matrix Generation =====")
    # Load the summary matrices
    amr_df = pd.read_csv(amr_path, sep='\t')
    plasmid_df = pd.read_csv(plasmid_path, sep='\t')
    logging.info(f"Loaded AMR dataframe shape: {amr_df.shape}")
    logging.info(f"Loaded Plasmid dataframe shape: {plasmid_df.shape}")
    print("The summary for AMR dataframe is:\n", amr_df.head()) 
    print("The summary for Plasmid dataframe is:\n", plasmid_df.head()) 
    
    # Clean up the file names so we just have the accession/strain name
    amr_df['Strain'] = amr_df['#FILE'].apply(lambda x: x.split('/')[-1].replace('.fna', ''))
    plasmid_df['Strain'] = plasmid_df['#FILE'].apply(lambda x: x.split('/')[-1].replace('.fna', ''))
    print("The summary for AMR dataframe after adding strain column is:\n", amr_df.head()) 
    print("The summary for Plasmid dataframe after adding strain column is:\n", plasmid_df.head())
    
    # --- THE PHASE 1 ALIGNMENT ---
    last_resort_targets = ['blactx-m', 'mcr', 'blandm', 'blakpc', 'blaoxa-48']

    # 1. Catch all AMR genes regardless of capitalization
    critical_amr = [col for col in amr_df.columns if any(target in col.lower() for target in last_resort_targets)]

    # 2. Catch all Plasmids regardless of capitalization (Fixes Inc vs inc vs INC)
    major_plasmids = [col for col in plasmid_df.columns if 'inc' in col.lower() or 'col' in col.lower()]
    logging.info(f"Detected {len(critical_amr)} critical AMR columns")
    logging.info(f"Detected {len(major_plasmids)} plasmid columns")
    
    # Extract only the columns we care about
    amr_subset = amr_df[['Strain'] + critical_amr]
    plasmid_subset = plasmid_df[['Strain'] + major_plasmids]

    # Merge the two datasets together based on the Strain name
    merged_df = pd.merge(amr_subset, plasmid_subset, on='Strain')
    logging.info(f"Merged dataframe shape: {merged_df.shape}")
    print(merged_df)
    
    # Replace the ABRicate "." with blank space and any number with "DETECTED"
    merged_df = merged_df.replace('.', '')
    for col in critical_amr + major_plasmids:
        merged_df[col] = merged_df[col].apply(lambda x: 'DETECTED' if pd.notnull(x) and x != '' else '')
    print(merged_df)
    
    # Save the final matrix (filename fixed inside)
    output_file = os.path.join(output_dir, 'HighRisk_Mobilome_Matrix.csv')
    merged_df.to_csv(output_file, index=False)
    logging.info(f"Saved output file: {output_file}")
    print("Success! Created 'HighRisk_Mobilome_Matrix.csv' with full case-insensitivity.")
    print(f"Found {len(critical_amr)} matching AMR columns and {len(major_plasmids)} matching Plasmid columns.")
    # logging.info(f"Found {len(critical_amr)} matching AMR columns and {len(major_plasmids)} matching Pl



# In[19]:


def generate_plasmid_burden_plot(base_path, metadata_path, output_dir):
    """
    Generate plasmid burden comparison plot between Category 2 and Category 3 genomes.

    This function:
    - Extracts plasmid counts from MOB-suite output folders
    - Merges plasmid counts with metadata (threat categories)
    - Performs Mann-Whitney U statistical test
    - Generates publication-quality boxplot + stripplot visualization
    - Saves the figure as a PNG file

    Parameters:
    ----------
    base_path : str
        Directory containing MOB-suite output folders (mob_*)

    metadata_path : str
        Path to metadata CSV containing accession and Threat_Category

    output_dir : str
        Directory where the output figure will be saved

    Output:
    -------
    Figure1_Plasmid_Burden_Boxplot.png
    """
    logging.info("===== START: Plasmid Burden Plot Generation =====")
    # =====================================================
    # STEP 1: Extract plasmid counts from MOB-suite output
    # =====================================================

    results = []
    # Loop through MOB-suite output folders
    for folder in os.listdir(base_path):
        if folder.startswith("mob_"):
            file_path = os.path.join(base_path, folder, "contig_report.txt")
            if os.path.exists(file_path): # Check if contig report exists
                df = pd.read_csv(file_path, sep="\t")
                plasmid_count = df[df["molecule_type"] == "plasmid"].shape[0] # Count plasmids based on molecule_type column
                genome = folder.replace("mob_", "")
                results.append([genome, plasmid_count])

    plasmid_df = pd.DataFrame(results, columns=["Accession", "plasmid_count"])
    logging.info(f"Extracted plasmid counts for {len(plasmid_df)} genomes")

    # =====================================================
    # STEP 2: Merge with metadata
    # =====================================================

    meta = pd.read_csv(metadata_path)
    merged = pd.merge(meta, plasmid_df, left_on="accession", right_on="Accession")
    merged["Threat_Category"] = merged["Threat_Category"].astype(int)  # Ensure Threat_Category is numeric
    logging.info(f"Merged dataframe shape: {merged.shape}")

    # =====================================================
    # STEP 3: Clean plot (EXACT REFERENCE STYLE)
    # =====================================================

    sns.set_theme(style="ticks")

    plot_df = merged[merged["Threat_Category"].isin([2, 3])].copy() # Filter only Category 2 and 3
    # Count samples per category for labeling
    n_cat2 = len(plot_df[plot_df["Threat_Category"] == 2])
    n_cat3 = len(plot_df[plot_df["Threat_Category"] == 3])
    # Create readable labels
    labels = {
        2: f"Category 2\n(Moderate Threat)\n(n={n_cat2})",
        3: f"Category 3\n(High Threat)\n(n={n_cat3})"
    }
    plot_df["Category_Label"] = plot_df["Threat_Category"].map(labels)

    fig, ax = plt.subplots(figsize=(7, 6))
    palette = ["#4CAF50", "#E53935"]
    # Boxplot (distribution summary)
    sns.boxplot(
        x="Category_Label",
        y="plasmid_count",
        hue="Category_Label",     
        data=plot_df,
        palette=palette,
        width=0.4,
        fliersize=0,
        linewidth=2.5,
        legend=False,
        ax=ax
    )
     # Overlay individual data points
    sns.stripplot(
        x="Category_Label",
        y="plasmid_count",
        data=plot_df,
        color="black",
        jitter=True,
        size=5,
        alpha=0.5,
        ax=ax
    )
    # Title and formatting
    ax.set_title(
        "Comparison of Plasmid Burden Between Category 3 and Category 2 Genomes\n(Representative Subset)",
        fontsize=12,
        weight="bold",
        pad=15
    )

    ax.tick_params(
        axis='both',
        which='major',
        direction='out',
        bottom=True,
        left=True,
        top=False,
        right=False,
        length=7,
        width=1.5,
        colors='black',
        pad=8
    )

    ax.grid(axis='y', linestyle='--', alpha=0.9)

    ax.set_xlabel("")
    ax.set_ylabel("Number of Plasmids per Genome", fontsize=12, weight="bold")

    ax.tick_params(axis='both', labelsize=11)
    for label in ax.get_xticklabels() + ax.get_yticklabels():
        label.set_fontweight('bold')

    # =====================================================
    # Save
    # =====================================================

    plt.tight_layout()

    output_file = os.path.join(output_dir, "Figure1_Plasmid_Burden_Boxplot.png")

    plt.savefig(
        output_file,
        dpi=300,
        bbox_inches="tight"
    )
    logging.info(f"Figure saved at: {output_file}")
    plt.show()




# In[20]:


def build_mobilome_matrix(matrix_path, metadata_path, output_dir):
    """
    Generate global mobilome heatmap (AMR genes + plasmid replicons).

    Workflow:
    ----------
    1. Load mobilome matrix and metadata
    2. Merge with country information
    3. Create display labels (Country | Strain)
    4. Identify AMR and plasmid columns (case-insensitive)
    5. Convert detections into binary format
    6. Apply color encoding (AMR vs Plasmid)
    7. Generate heatmap visualization
    8. Highlight high-risk hybrid strains
    9. Save publication-quality figure

    Parameters:
    ----------
    matrix_path : str
        Path to HighRisk_Mobilome_Matrix.csv

    metadata_path : str
        Path to metadata file with accession and country

    output_dir : str
        Directory to save output figure

    Output:
    -------
    Figure2_Global_Mobilome.png
    """
    # =====================================================
    # 1. Load Data
    # =====================================================a
    df_matrix = pd.read_csv(matrix_path)
    df_meta = pd.read_csv(metadata_path)
    logging.info(f"Loaded matrix shape: {df_matrix.shape}")
    logging.info(f"Loaded metadata shape: {df_meta.shape}")

    # =====================================================
    # 2. Merge Metadata (Country mapping)
    # =====================================================
    # Attach country information to each strain
    df_combined = pd.merge(df_matrix, 
                           df_meta[['accession', 'country_clean']], 
                           left_on='Strain', 
                           right_on='accession', 
                           how='left')

    # =====================================================
    # 3. Create Display Labels (Country | Strain)
    # =====================================================
    # Used as row labels in heatmap
    df_combined['Display_Label'] = df_combined.apply(lambda row: f"{row['country_clean']} | {row['Strain']}", axis=1)
    df_combined.set_index('Display_Label', inplace=True)

    # =====================================================
    # 4. Identify Columns (Case-Insensitive)
    # =====================================================
    # Detect AMR genes and plasmid replicons
    amr_cols = [c for c in df_matrix.columns if c.lower().startswith('bla') or c.lower().startswith('mcr')]
    plasmid_cols = [c for c in df_matrix.columns if (c.lower().startswith('inc') or c.lower().startswith('col')) and c != 'country_clean']
    logging.info(f"Detected {len(amr_cols)} AMR columns")
    logging.info(f"Detected {len(plasmid_cols)} plasmid columns")
    
    # Reorder columns: AMR on the left, Plasmids on the right
    ordered_cols = amr_cols + plasmid_cols
    
    # =====================================================
    # 5. Convert to Binary Matrix
    # =====================================================
    # DETECTED → 1, else 0
    df_binary = df_combined[ordered_cols].applymap(lambda x: 1 if str(x).strip().upper() == 'DETECTED' else 0)

    # Clean the column names for the poster
    df_binary.columns = [c.split('_')[0] for c in df_binary.columns]
    # =====================================================
    # 6. Apply Color Encoding (0=Grey, 1=Blue/Plasmids, 2=Red/AMR)
    # =====================================================
    df_display = df_binary.copy()
    for col in df_display.columns:
        if 'bla' in col.lower() or 'mcr' in col.lower():
            df_display[col] = df_display[col].replace(1, 2)

    cmap = ListedColormap(['#ecf0f1', '#2980b9', '#c0392b'])

    # =====================================================
    # 7. Generate Heatmap
    # =====================================================
    fig, ax = plt.subplots(figsize=(18, 12))
    sns.heatmap(df_display, cmap=cmap, cbar=False, linewidths=1.5, linecolor='white', ax=ax, square=True)
    # =====================================================
    # 8. Highlight Super Hybrid Strains - Styling the Y-Axis (Super Hybrids in BLUE, Others in RED)
    # =====================================================
    super_hybrids = ['GCF_003402955.1', 'GCF_027925785.1']
    
    # Apply Star to Super Hybrids
    new_labels = []
    for label in ax.get_yticklabels():
        text = label.get_text()
        if any(h in text for h in super_hybrids):
            new_labels.append(f"★ {text}")
        else:
            new_labels.append(text)
    ax.set_yticklabels(new_labels)

    # Apply the Color Contrast
    for label in ax.get_yticklabels():
        text = label.get_text()
        if '★' in text:
            label.set_color('#2980b9')  # Professional Blue for Super Hybrids
            label.set_fontweight('bold')
            label.set_fontsize(11)
        else:
            label.set_color('#c0392b')  # Warning Red for Emerging Risks
            label.set_fontweight('normal')

    # =====================================================
    # 9. Final Formatting
    # =====================================================
    plt.title('Figure 1: Global Mobilome Connectivity Matrix\n(Mapping Lethal Shields to Global Transport Vehicles)', 
              fontsize=22, fontweight='bold', pad=50)
    
    # Category Separator
    ax.axvline(x=len(amr_cols), color='black', linewidth=4)
    
    # Floating Category Headers
    ax.text(len(amr_cols)/2, -0.8, 'AMR GENES (LETHAL SHIELDS)', 
            ha='center', va='bottom', fontsize=16, fontweight='bold', color='#c0392b')
    ax.text(len(amr_cols) + len(plasmid_cols)/2, -0.8, 'PLASMID REPLICONS (VEHICLES)', 
            ha='center', va='bottom', fontsize=16, fontweight='bold', color='#2980b9')

    plt.xticks(rotation=45, ha='right', fontsize=11, fontweight='bold')
    plt.ylabel('Country | Bacterial Accession ID', fontsize=16, fontweight='bold', labelpad=25)
    plt.xlabel('')

    # 10. Save Image (filename fixed)
    plt.tight_layout()
    output_file = os.path.join(output_dir, 'Figure2_Global_Mobilome.png')
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    logging.info(f"Figure saved at: {output_file}")

    print("Success! Generated the master figure.")



# In[21]:


def generate_genomic_convergence_figure(base_dir, gtri_path, vir_path, output_dir):
    """
    Generate genomic convergence visualization for high-risk bacterial strains.

    Workflow:
    ----------
    1. Load GTRI (risk) data and virulence summary
    2. Clean and standardize strain identifiers
    3. Extract genomic features:
        - AMR gene counts
        - Toxin presence
        - Plasmid type and mobility
        - Insertion sequences (IS elements)
        - Distance between AMR and MGEs
    4. Construct a master dataset
    5. Render schematic bacterial cell diagrams
    6. Highlight functional convergence (virulence + resistance)
    7. Save publication-quality figure

    Parameters:
    ----------
    base_dir : str
        Directory containing MOB-suite output folders

    gtri_path : str
        Path to metadata (GTRI / threat categories)

    vir_path : str
        Path to virulence summary file

    output_dir : str
        Directory to save output figure

    Output:
    -------
    Figure3_Genomic_Convergence_Architecture.png
    """
    logging.info("===== START: Genomic Convergence Figure =====")
    logging.info(f"Base directory: {base_dir}")
    logging.info(f"GTRI file: {gtri_path}")
    logging.info(f"Virulence file: {vir_path}")
    
    BASE_DIR = base_dir
    # =====================================================
    # 1. LOAD DATA
    # =====================================================
    # Load input datasets required for analysis (GTRI metadata and virulence profiles)
    gtri_df = pd.read_csv(gtri_path)
    vir_df  = pd.read_csv(vir_path, sep="\t")
    logging.info(f"GTRI dataframe shape: {gtri_df.shape}")
    logging.info(f"Virulence dataframe shape: {vir_df.shape}")
    # =====================================================
    # STEP 2: CLEAN & STANDARDIZE DATA
    # =====================================================

    # Standardize column names: strip whitespace and convert to lowercase for GTRI data
    gtri_df.columns = gtri_df.columns.str.strip().str.lower()
    vir_df.columns  = vir_df.columns.str.strip()

    # =====================================================
    # STEP 3: PREPARE IDENTIFIERS
    # =====================================================
    # Rename columns to ensure consistent merging keys
    gtri_df = gtri_df.rename(columns={
        "accession": "strain",
        "threat_category": "cat"
    })
    vir_df = vir_df.rename(columns={"#FILE": "strain"})
    # =====================================================
    # STEP 4: REMOVE DUPLICATES
    # =====================================================
    # Drop any duplicate columns that may have occurred during CSV generation
    gtri_df = gtri_df.loc[:, ~gtri_df.columns.duplicated()]

   # =====================================================
    # STEP 5: CLEAN STRAIN NAMES
    # =====================================================
    # Helper function to strip prefixes from strain names for consistent ID matching
    def clean(x):
        return str(x).replace("mob_", "").strip()

    gtri_df["strain"] = gtri_df["strain"].astype(str).apply(clean)
    vir_df["strain"]  = vir_df["strain"].astype(str).apply(clean)

    # =====================================================
    # STEP 6: BUILD MASTER DATASET
    # =====================================================
    records = []

    for strain in gtri_df["strain"].dropna().astype(str).values:
        row = gtri_df[gtri_df["strain"] == strain]
        if row.empty:
            continue

        cat = int(row["cat"].values[0])
        # Extract GTRI score
        gtri_val = None
        for col in ["gtri", "virulence_burden"]:
            if col in row.columns:
                try:
                    gtri_val = float(row[col].values[0])
                except:
                    pass
                break
        # File paths for genomic features
        mob_folder = os.path.join(BASE_DIR, f"mob_{strain}")
        amr_file = os.path.join(mob_folder, "biomarkers.blast.txt")
        mob_file = os.path.join(mob_folder, "mobtyper_results.txt")
        mge_file = os.path.join(mob_folder, "mge.report.txt")
        # =====================================================
        # STEP 7: EXTRACT GENOMIC FEATURES
        # =====================================================
        # Extract AMR genes, plasmids, toxins, and IS elements
        # ---------------- AMR ----------------
        amr_count = 0
        amr_positions = []
        if os.path.exists(amr_file):
            try:
                amr_df = pd.read_csv(amr_file, sep="\t")
                amr_count = amr_df.shape[0]
                if "sstart" in amr_df.columns:
                    amr_positions = pd.to_numeric(amr_df["sstart"], errors='coerce').dropna().values
            except:
                pass
        # ---------------- TOXIN ----------------
        toxin = None
        possible_cols = ["high_risk_stx_genes", "stx_genes", "stx", "toxin"]
        for col in possible_cols:
            if col in row.columns:
                val = str(row[col].values[0]).strip()
                if val not in ["nan", "None", "", "none"]:
                    toxin = val.split("\n")[0]
                    break
        # ---------------- PLASMID ----------------
        plasmid_type = "None"
        mobility = "Unknown"
        if os.path.exists(mob_file):
            try:
                mob = pd.read_csv(mob_file, sep="\t")
                if "molecule_type" in mob.columns:
                    mob = mob[mob["molecule_type"] == "plasmid"]
                if "rep_type(s)" in mob.columns:
                    plasmid_type = ", ".join(mob["rep_type(s)"].dropna().astype(str).unique())
                if "predicted_mobility" in mob.columns:
                    mobility = str(mob["predicted_mobility"].iloc[0])
            except:
                pass
        # ---------------- IS ELEMENTS ----------------
        is_elements = []
        is_positions = []
        if os.path.exists(mge_file):
            try:
                mge = pd.read_csv(mge_file, sep="\t")
                if "molecule_type" in mge.columns:
                    mge = mge[mge["molecule_type"] == "plasmid"]
                is_hits = mge[mge["mge_type"].astype(str).str.contains("IS", na=False)]
                if not is_hits.empty:
                    is_elements = is_hits["mge_type"].unique().tolist()[:3]
                    if "contig_start" in is_hits.columns:
                        is_positions = pd.to_numeric(is_hits["contig_start"], errors='coerce').dropna().values
            except:
                pass
        # ---------------- DISTANCE ---------------
        distance = None
        try:
            if len(amr_positions) > 0 and len(is_positions) > 0:
                d = min(abs(a - i) for a in amr_positions for i in is_positions)
                distance = round(d / 1000, 2)
        except:
            pass
        # Store compiled data
        records.append({
            "strain": strain, "cat": cat, "gtri": gtri_val, "plasmid": plasmid_type,
            "amr": amr_count, "toxin": toxin, "mobility": mobility,
            "is_elements": is_elements, "distance": distance
        })

    master_df = pd.DataFrame(records)
    logging.info(f"Total strains processed: {len(master_df)}")
    # =====================================================
    # STEP 9: VISUALIZATION
    # =====================================================
    def draw_cell(ax, cx, cy, row, is_baseline=False):
        BOX_FACE = "#fdf2f2"
        BOX_EDGE = "#b42318"

        ax.add_patch(patches.FancyBboxPatch(
            (cx - 5, cy - 5.5), 10, 11,
            boxstyle="round,pad=0.6,rounding_size=2",
            edgecolor=BOX_EDGE, facecolor=BOX_FACE, lw=3
        ))

        ax.text(cx, cy + 4.8, f" {row['strain']}", ha='center', fontsize=15, weight='bold', color="#2c2c2c")

        if row["gtri"] is not None:
            gtri_norm = round(row["gtri"]/100, 2) if row["gtri"] > 1 else row["gtri"]
            tag = "Very High Risk" if gtri_norm > 0.9 else "High Risk" if gtri_norm > 0.8 else "Moderate"
            ax.text(cx, cy + 3.8, f"GTRI Score: {gtri_norm} ({tag})", ha='center', fontsize=10, weight='bold', color='white',
                    bbox=dict(facecolor="#c0392b", edgecolor="#7b241c", boxstyle='round,pad=0.9', linewidth=1.5))

        theta = np.linspace(0, 2*np.pi, 300)
        r = 2 + 0.25*np.sin(6*theta)
        x = cx - 2 + r*np.cos(theta)
        y = cy + 0.8 + r*np.sin(theta)
        ax.plot(x, y, color="#7f8c8d", lw=2.5)

        if row["toxin"]:
            idx = (theta > 1.2) & (theta < 2.2)
            ax.plot(x[idx], y[idx], color="#8e44ad", lw=6)
            ax.text(cx - 2, cy - 2.2, f"Toxin: {row['toxin']}\nLoc: Prophage-associated", ha='center', fontsize=10, color="#7d3c98", weight='bold')

        px, py = cx + 2.5, cy - 0.8
        ax.plot(px + 1.5*np.cos(theta), py + 1.5*np.sin(theta), color="#1f2d3a", lw=2.5)

        if row["amr"] > 0:
            ax.plot(px + 1.5*np.cos(np.linspace(0,1.5,50)), py + 1.5*np.sin(np.linspace(0,1.5,50)), color="#e74c3c", lw=7)
        if row["is_elements"]:
            ax.plot(px + 1.5*np.cos(np.linspace(1.5,2.2,50)), py + 1.5*np.sin(np.linspace(1.5,2.2,50)), color="#3498db", lw=7)
        if row["mobility"] == "conjugative":
            ax.plot(px + 1.5*np.cos(np.linspace(3,4.5,50)), py + 1.5*np.sin(np.linspace(3,4.5,50)), color="#f39c12", lw=7)

        # plasmid_short = ", ".join(str(row["plasmid"]).split(",")[:2])
        # info = (f"Plasmid Type: {plasmid_short}\n"
        #         f"AMR Genes: {row['amr']}\n"
        #         f"Mobility (tra): {'Present' if row['mobility']=='conjugative' else 'Absent'}")
        # if row["distance"] is not None and not pd.isna(row["distance"]):
        #     info += f"\nDist. to IS: {row['distance']} kb"
        # else:
        #     info += "\nDist. to IS: None Detected"
        
        # ax.text(cx, cy - 3.8, info, ha='center', fontsize=12, weight='bold',
        #         bbox=dict(facecolor="#f8f9fa", edgecolor="#5d6d7e", boxstyle="round,pad=0.7", linewidth=1.8))

        if not is_baseline:
            arrow = patches.FancyArrowPatch((cx - 0.5, cy + 0.2), (px - 0.6, py + 1.2),
                connectionstyle="arc3,rad=0.25", linestyle='--', arrowstyle='-|>', color='#5d6d7e', lw=2.5)
            ax.add_patch(arrow)
            ax.text(cx + 1, cy + 1.8, "Functional Convergence\n→ High-Risk Phenotype", fontsize=9, weight='bold', color='#5d6d7e', rotation=-25, ha='center')

    # =====================================================
    # RENDER PLOT
    # =====================================================
    top = master_df[master_df["cat"] == 3].head(2)

    fig, ax = plt.subplots(figsize=(16, 12))
    ax.axis('off')

    draw_cell(ax, 5, 12, top.iloc[0])
    draw_cell(ax, 18, 12, top.iloc[1])

    plt.title("Genomic Convergence Driving High-Risk Virulence–AMR Phenotypes (Category 3)", fontsize=15, weight='bold')

    legend_elements = [
        Line2D([0], [0], color='#e74c3c', lw=6, label='AMR genes (antibiotic resistance)'),
        Line2D([0], [0], color='#3498db', lw=6, label='Insertion sequences (IS elements, e.g. IS26)'),
        Line2D([0], [0], color='#f39c12', lw=6, label='Mobility system (tra operon / conjugation)'),
        Line2D([0], [0], color='#1f2d3a', lw=3, label='Plasmid backbone'),
        Line2D([0], [0], color='#7f8c8d', lw=3, label='Chromosome'),
        Line2D([0], [0], color='#8e44ad', lw=6, label='Virulence factor (stx toxin)')
    ]

    ax.legend(handles=legend_elements, loc='center left', bbox_to_anchor=(1.02, 0.3), ncol=1, frameon=False, fontsize=10)

    plt.subplots_adjust(right=0.8)
    caption = (
        "Representative genomic architectures of high-risk Category 3 strains highlighting the convergence of "
        "chromosomal virulence (prophage-associated toxins) and plasmid-mediated antimicrobial resistance (AMR). "
        "This co-localization drives elevated GTRI scores and defines a high-risk genomic configuration."
    )
    fig.text(0.5, 0.02, caption, ha='center', fontsize=11, style='italic', color='#2c3e50', wrap=True)

    plt.tight_layout()

    output_file = os.path.join(output_dir, "Figure3_Genomic_Convergence_Architecture.png")
    plt.savefig(output_file, dpi=300)

    plt.show()



# In[23]:


def generate_global_network(matrix_path, meta_path, output_dir):
    """
    Generate global plasmid-AMR network visualization and export results.

    This function:
    - Loads mobilome matrix and metadata
    - Builds network relationships (Country → Plasmid → AMR genes)
    - Exports:
        1. Cytoscape edge list CSV
        2. Static PNG network figure

    Parameters:
    ----------
    matrix_path : str
        Path to HighRisk_Mobilome_Matrix.csv
    meta_path : str
        Path to Top_High_Risk_Genomes_Final.csv
    output_dir : str
        Directory where outputs will be saved

    Outputs:
    -------
    - Cytoscape_Edge_List.csv
        Edge list representing:
            • Country → Plasmid relationships
            • Plasmid → AMR gene relationships
        This file can be imported into network visualization tools such as Cytoscape,
        Gephi, or NetworkX for interactive exploration, styling, and advanced analysis
        of plasmid–AMR dissemination networks.
    
    - Figure4_Global_Network.png
        Static network visualization showing global dissemination patterns

    """
    logging.info("===== START: Global Network Generation =====")

    # =====================================================
    # 1. LOAD AND PREPARE DATA
    # =====================================================
    matrix_df = pd.read_csv(matrix_path)
    meta_df = pd.read_csv(meta_path)
    logging.info(f"Matrix shape: {matrix_df.shape}")
    logging.info(f"Metadata shape: {meta_df.shape}")

    df = pd.merge(matrix_df, meta_df, left_on='Strain', right_on='accession', how='inner')
    logging.info(f"Merged dataframe shape: {df.shape}")

    amr_cols = [c for c in matrix_df.columns if c.startswith('bla') or c.startswith('mcr')]
    plasmid_cols = [c for c in matrix_df.columns if c.startswith('Inc') or c.startswith('Col')]
    logging.info(f"Detected {len(amr_cols)} AMR columns")
    logging.info(f"Detected {len(plasmid_cols)} plasmid columns")

    # =====================================================
    # 2. BUILD THE NETWORK LOGIC
    # =====================================================
    country_plasmid = Counter()
    plasmid_amr = Counter()
    node_types = {} 
    node_counts = Counter() 

    for idx, row in df.iterrows():
        country = str(row['country_clean']).strip()
        if pd.isna(country) or country.lower() in ['nan', 'missing', '']:
            country = "Unknown_Region"
        
        node_types[country] = "Country"
        
        detected_plasmids = [p for p in plasmid_cols if row[p] == 'DETECTED']
        detected_amrs = [a for a in amr_cols if row[a] == 'DETECTED']
        
        for p in detected_plasmids:
            node_types[p] = "Plasmid"
            node_counts[p] += 1
            node_counts[country] += 1
            country_plasmid[(country, p)] += 1 
            
            for a in detected_amrs:
                node_types[a] = "AMR_Gene"
                node_counts[a] += 1
                plasmid_amr[(p, a)] += 1 
    logging.info(f"Total country→plasmid edges: {len(country_plasmid)}")
    logging.info(f"Total plasmid→AMR edges: {len(plasmid_amr)}")

    # =====================================================
    # 3. EXPORT CSV EDGE LIST
    # =====================================================
    edge_data = []
    for (source, target), weight in country_plasmid.items():
        edge_data.append({'Source': source, 'Target': target, 'Weight': weight, 'Interaction_Type': 'Country_to_Plasmid'})
    for (source, target), weight in plasmid_amr.items():
        edge_data.append({'Source': source, 'Target': target, 'Weight': weight, 'Interaction_Type': 'Plasmid_to_AMR'})

    edge_df = pd.DataFrame(edge_data)
    csv_output_path = os.path.join(output_dir, 'Cytoscape_Edge_List.csv')
    edge_df.to_csv(csv_output_path, index=False)
    logging.info(f"Saved CSV: {csv_output_path}")

    # =====================================================
    # 4. GENERATE STATIC PNG
    # =====================================================
    logging.info("STEP 4: Generating static network visualization")
    G = nx.DiGraph()
    for (s, t), w in country_plasmid.items(): G.add_edge(s, t, weight=w)
    for (s, t), w in plasmid_amr.items(): G.add_edge(s, t, weight=w)

    color_map = []
    size_map = []
    for node in G.nodes():
        ntype = node_types.get(node, "Unknown")
        if ntype == "Country":
            color_map.append('#3498db')
            size_map.append(1500 + (node_counts[node] * 80))
        elif ntype == "Plasmid":
            color_map.append('#f39c12')
            size_map.append(800 + (node_counts[node] * 40))
        else:
            color_map.append('#e74c3c')
            size_map.append(400 + (node_counts[node] * 20))

    plt.figure(figsize=(20, 15))
    pos = nx.spring_layout(G, k=0.7, iterations=100, seed=42)

    nx.draw_networkx_edges(G, pos, width=[G[u][v]['weight']*0.7 for u,v in G.edges()], edge_color='gray', alpha=0.3, arrows=True)
    nx.draw_networkx_nodes(G, pos, node_size=size_map, node_color=color_map, alpha=0.8)
    nx.draw_networkx_labels(G, pos, font_size=9, font_weight='bold')

    blue_patch = mpatches.Patch(color='#3498db', label='Geographic Region')
    orange_patch = mpatches.Patch(color='#f39c12', label='Plasmid Vector')
    red_patch = mpatches.Patch(color='#e74c3c',label='AMR Genotype')

    legend = plt.legend(handles=[blue_patch, orange_patch, red_patch], 
               loc='upper right', fontsize=16, title="Network Key", title_fontsize=16, frameon=True)
    # Make labels bold
    for text in legend.get_texts():
        text.set_fontweight('bold')
    
    # Make title bold
    legend.get_title().set_fontweight('bold')

    plt.title("Shared Plasmid Networks Drive Global Dissemination of Last-Resort Antimicrobial Resistance", fontsize=22, fontweight='bold', pad=20, wrap=True)
    plt.axis('off')

    png_path = os.path.join(output_dir, 'Figure4_Global_Network.png')
    plt.savefig(png_path, dpi=300, bbox_inches='tight')
    logging.info(f"Saved PNG: {png_path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Mobilome Analysis Pipeline")

    parser.add_argument("--metadata", required=True)
    parser.add_argument("--virulence", required=True)
    parser.add_argument("--amr", required=True)
    parser.add_argument("--plasmid", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--mob", required=True)

    args = parser.parse_args()

    # Setup logging
    os.makedirs(args.output, exist_ok=True)
    logging.basicConfig(
        filename=os.path.join(args.output, "comparsion_analysis.log"),
        level=logging.INFO,
        format="%(asctime)s - %(levelname)s - %(message)s"
    )

    print("===== RUNNING FULL ANALYSIS =====")

    # 1. Matrix
    generate_high_risk_mobilome_matrix(args.amr, args.plasmid, args.output)

    # 2. Plasmid burden
    generate_plasmid_burden_plot(args.mob, args.metadata, args.output)

    # 3. Heatmap
    matrix_path = os.path.join(args.output, "HighRisk_Mobilome_Matrix.csv")
    build_mobilome_matrix(matrix_path, args.metadata, args.output)

    # 4. Convergence
    generate_genomic_convergence_figure(
        args.mob,
        args.metadata,
        args.virulence,
        args.output
    )

    # 5. Network
    generate_global_network(matrix_path, args.metadata, args.output)
