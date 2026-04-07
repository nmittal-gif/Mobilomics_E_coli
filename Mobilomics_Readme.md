### Mobilome Analysis Pipeline

This pipeline performs comprehensive mobilome analysis, including genome processing, AMR detection, virulence profiling, plasmid identification, MOB-suite analysis, and global network visualization. It generates statistical summaries and publication-quality figures to study plasmid-mediated antimicrobial resistance dissemination.

### You can run the pipeline in two ways:

1. **Local Execution (Bash Script)**

- Run the pipeline directly on your system.
    - `bash run_mobilomics_pipeline.sh`
 - Executes the full pipeline automatically
 - Requires all dependencies installed locally 

2. **Containerized Execution (Docker)**
 - Ensures reproducibility and avoids dependency issues.
    - Build Docker Image:
        - `docker build -t mobilome_pipeline .`
    - Run Container:
        - `docker run --rm \ -v $(pwd):/app \ -v $(pwd)/mob_db_data:/mob_db \mobilome_pipeline`
    - MOB-suite Database Handling
        - The MOB-suite database (mob_init) is not included in the Docker image because:
            - The database is large
            - Requires downloading from the internet
            - May fail due to network issues during build
            - Increases image size significantly
            - Slows down the build process

    - Therefore, the MOB-suite database is initialized at runtime using:
        - mob_init -d /mob_db
## Benefits of Docker:
 - No dependency conflicts
 - Consistent results across systems
 - Isolated and clean environment

### Pipeline Workflow

1. **Genome Analysis**
    - Computes genome length and GC content
    - Generates distribution plots
2. **AMR Detection (ResFinder)**
    - Uses Abricate
        - Identifies antimicrobial resistance genes
        - Produces AMR summary reports
3. **Virulence Detection (VFDB)**
    - Detects virulence-associated genes
    - Generates virulence summary reports
4. **Plasmid Detection (PlasmidFinder)**
    - Identifies plasmid replicons
    - Produces plasmid summary
5. **MOB-suite Analysis**
    - Runs mob_recon on each genome
    - Extracts plasmid information
    - Generates MOB-suite output directories
6. **Comparative Analysis**
    - Integrates AMR, plasmid, and virulence data
    - Generates:
        - Mobilome matrix
        - Plasmid burden analysis
        - Heatmaps
        - Genomic convergence analysis
7. **Network Analysis**
    - Builds global network:
        - Country → Plasmid → AMR genes
    - Generates:
        - Cytoscape edge list
        - Network visualization

## Input Files

**Place all required files inside**:
 `/app/Data_Files/`

**Required Inputs**:
`genomes/*.fna` → Genome FASTA files
`Top_High_Risk_Genomes_Final.csv` → Metadata file

**Output Files**

## All outputs are saved in:
`/app/Results/`

# Generated Outputs:

- Genome Analysis
    - `genome_metrics.csv`- Basic assembly statistics including genome length and GC content for every file.
    - `gc_content_distribution.png` - A histogram visualizing the variation in GC percentages across your samples.
    - `genome_length_distribution.png` -A plot showing the distribution of total base pairs per genome.
    - `Global_Risk_Distribution.png` -Visualization of global risk category distribution.

- ABRicate Summaries
    - `First_AMR_results.tsv & AMR_Summary.tsv` - Raw and summarized antimicrobial resistance gene findings from the ResFinder database.
    - `First_Virulence_results.tsv & Virulence_Summary.tsv` - Identified virulence factors from the VFDB database.
    - `plasmids_results.tsv & Plasmid_Summary.tsv` -  Plasmid replicons detected using PlasmidFinder.

- MOB-suite Analysis
    - `mob_output/` → MOB-suite results for each genome.

- Comparative Analysis
    - `HighRisk_Mobilome_Matrix.csv` - The master matrix that integrates AMR genes, virulence factors, and plasmid data for each high-risk genome. 
    - `Figure1_Plasmid_Burden_Boxplot.png` - Comparison of plasmid burden between Category 2 and Category 3 genomes.
    - `Figure2_Global_Mobilome.png` - Mobilome heatmap visualization.
    - `Figure3_Genomic_Convergence_Architecture.png` - A specific visualization showing how AMR and virulence genes co-occur on the same mobile genetic elements.

- Network Analysis
    - `Cytoscape_Edge_List.csv`- Can be used in Cytoscape, Gephi, or NetworkX for further analysis.
    - `Figure4_Global_Network.png`- Global plasmid-AMR dissemination network.

## Requirements
**System Requirements**
    - `Linux / Ubuntu`
    - `Python 3.8+`
**Required Tools**
    - `abricate`
    - `MOB-suite`
    - `NCBI datasets CLI`
**Main Libraries:**
    - `pandas`
    - `numpy`
    - `matplotlib`
    - `seaborn`
    - `networkx`
    - `scipy`

## 👩‍💻Author

Neha Mittal