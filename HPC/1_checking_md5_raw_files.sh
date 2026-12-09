#!/bin/bash

# script to check the integrity of the raw files
# md5 sequences is provided by the company and we will be 
# running our own md5 to match the integrity

# we have file and then .md5 extension
# EASY, just use "md5sum --check" with command line tool

script_dir=$(dirname "$0")
source "$script_dir/config.yaml"

# change dir to the raw data folder
cd ${RAW_FILES}

ls -1 md5.txt | while read line; do cat $line ; done | md5sum -c > md5_integrity_check.txt

echo "md5 checksum completed"
