IBBC - Week 3 - Paired-end reads: quality control, cleaning and organelle assembly

-----------

1. OVERVIEW

This set of scripts takes paired-end FASTQ reads and runs, for every sample:

  1. FastQC      quality control of the raw reads
  2. fastp       trimming / filtering of the reads
  3. FastQC      quality control of the cleaned reads
  4. GetOrganelle  assembly of the organelle genome from the cleaned reads

Then it collects all results into one summary table. It aims to achieve:
  - Reproducible and portable: no hard coded paths. Everything is a variable at the top of each script or a command line option, so the scripts can be used on another dataset with minimal changes.
  - Re-runnable: finished samples are skipped; selected samples/steps can be re-run with different parameters.
  - Everything is recorded in log files.
  - The raw reads are never modified.

2. SCRIPTS

  diretorios.sh         Script 1. Creates the project folder structure.
  reads.sh		Extra script. Collects the reads into 1_raw_data and checks them (pairs, corrupted files, read counts).
  script2.sh		Main pipeline: FastQC -> fastp -> FastQC -> GetOrganelle, sample by sample.
  script3.sh		Summary table of fastp statistics and GetOrganelle assemblies for all samples.

3. FOLDER STRUCTURE (created by diretorios.sh)

  Project_ibbc_David/
    1_raw_data/            input reads (never modified)
    2_metadata/            sample lists and read checks
    3_reference_genomes/   reference genomes (if needed)
    4_data_analysis/       all results
        01_fastqc_raw/         FastQC reports of the raw reads
        02_fastp/              cleaned reads + fastp html/json reports
        03_fastqc_clean/       FastQC reports of the cleaned reads
        04_getorganelle/       one folder per sample with the assembly
        05_summary/            summary table + all assemblies in one folder
        .status/               ".done" markers (used to skip finished samples)
    5_scripts/             the scripts
        logs/                  all log files


4. REQUIREMENTS

  - Linux server with bash (version 4 or higher)
  - FastQC (tested with v0.13.0), fastp (tested with v1.4.0)
  - GetOrganelle (tested with v1.7.7.1) with its database installed, e.g.: get_organelle_config.py --add embplant_pt
  - python3 (only used by resumo_resultados.sh to read the fastp .json files)

IMPORTANT - CONDA ENVIRONMENTS
  The tools are installed in two different conda environments:

    tools_qc    ->  fastqc and fastp
    organelle   ->  get_organelle_from_reads.py (GetOrganelle)

  Because of this, the pipeline has to be run in TWO PHASES, activating the right environment before each one (see section 6). If the environment is wrong, the script stops at the start and the log says which program was not found in the PATH.


5. INPUT FILES

The reads must be in 1_raw_data and named with a common suffix for R1 and R2:

    SAMPLE<R1_SUFFIX>   and   SAMPLE<R2_SUFFIX>

The suffixes are set at the top of verificar_reads.sh and processar_fastq.sh (variables R1_SUFFIX and R2_SUFFIX). They must be identical in both scripts.
Examples:
    R1_SUFFIX="_R1.fastq.gz"   R2_SUFFIX="_R2.fastq.gz"
    R1_SUFFIX="1.trimP.fastq.gz"   R2_SUFFIX="2.trimP.fastq.gz"
The sample name is the file name without the suffix.


6. HOW TO RUN (STEP BY STEP)

Run all commands inside the scripts folder:

    cd ~/Project_ibbc_David/5_scripts

STEP 1 - Create the folders (only once)
    bash diretorios.sh

STEP 2 - Collect and check the reads
    bash reads.sh -d /path/to/folder/with/fastq -c

    - Part A (only with -d): searches the folder and its subfolders and copies the reads to 1_raw_data (-m link makes symbolic links, -m move moves them). Use -s "NAME1 NAME2" for exact sample names or -P "PREFIX1 PREFIX2" for name prefixes. It never overwrites files and asks for confirmation (-y skips).
    - Part B (always): checks that every sample has R1 and R2, that the gzip files are not corrupted and (-c) that R1 and R2 have the same number of reads.
    - Writes 2_metadata/samples.txt (good samples), samples_with_problems.txt and reads_check.tsv. Fix any problem before continuing.
    - If the reads are already in 1_raw_data, run it without -d.

STEP 3 - Phase 1: FastQC + fastp   (environment: tools_qc)
    conda activate tools_qc
    bash script2.sh -s ~/Project_ibbc_David/2_metadata/samples.txt -S qc_raw,fastp,qc_clean

STEP 4 - Phase 2: GetOrganelle     (environment: organelle)
    conda activate organelle
    bash script2.sh -s ~/Project_ibbc_David/2_metadata/samples.txt -S organelle

    Phase 2 uses the cleaned reads produced by fastp in Phase 1, so Phase 1 must finish first. Samples already finished are skipped automatically.

STEP 5 - Summary of the results
    bash script3.sh

7. OPTIONS OF script2.sh

  -p NAME   project folder name in $HOME            (default: Project_ibbc_David)
  -s FILE   text file with sample names (one per line); default: all samples found
  -S STEPS  steps to run, comma separated: qc_raw,fastp,qc_clean,organelle
  -t N      threads per tool                         (default: 4)
  -f        force: redo even if the step was already done
  -T TAG    tag for a re-run; results go to folders with the suffix _TAG
  -q N      fastp minimum base quality               (default: 20)
  -l N      fastp minimum read length                (default: 50)
  -F TYPE   GetOrganelle genome type                 (default: embplant_pt)
  -h        show the help

Other parameters (GetOrganelle rounds and k-mers, suffixes) are variables in the "DEFAULT SETTINGS" section at the top of the script.

8. OUTPUTS

  4_data_analysis/02_fastp/SAMPLE_clean_R1.fastq.gz, SAMPLE_clean_R2.fastq.gz
                           cleaned reads
  4_data_analysis/02_fastp/SAMPLE_fastp.html / .json
                           fastp reports
  4_data_analysis/01_fastqc_raw/ and 03_fastqc_clean/
                           FastQC reports (before and after cleaning)
  4_data_analysis/04_getorganelle/SAMPLE/
                           GetOrganelle output of each sample
  4_data_analysis/05_summary/summary_samples.tsv
                           one line per sample: raw reads, clean reads, % kept, Q30, GC, assembly status (complete / incomplete / no_assembly), number of sequences, total length (bp)
  4_data_analysis/05_summary/assemblies/
                           all assemblies in one folder (sample.status.fasta)

9. LOGS

All logs are in 5_scripts/logs/. Every execution creates a new log with date and time, which records the parameters used, the tool versions, and the result of each sample and step (OK / SKIP / FAIL).
  - processar_fastq_<date>.log        main pipeline log
  - SAMPLE_<step>.log                 detailed output of each tool for each sample
  - verificar_reads_<date>.log        collection and check of the reads
  - resumo_resultados_<date>.log      summary
  - directoriesCreation.log           creation of the folders
When something fails, look at the SAMPLE_<step>.log of that sample.
