#!/bin/bash

set -e

# Variables.
project_name="Project_ibbc_David"

# $HOME = /home/userID.
project_dir="$HOME/$project_name"

# mkdir creates the directories
mkdir -p "$project_dir/1_raw_data"
mkdir -p "$project_dir/2_metadata"
mkdir -p "$project_dir/3_reference_genomes"
mkdir -p "$project_dir/4_data_analysis"
mkdir -p "$project_dir/5_scripts/logs"

# Saves the directories with a respective date and hour of creation and keeps the locations onto a .log file and adds a line.
log_file="$project_dir/5_scripts/logs/directoriesCreation.log"
echo "$(date '+%Y-%m-%d %H:%M:%S') - The structure was created or confirmed: $project_dir" >> "$log_file"

# Shows where the directories were created and are located
echo "Directories are ready on: $project_dir"
echo "Everything kept on: $log_file"
