#!/bin/sh

#SBATCH --ntasks=1                      # We use 1 threads
#SBATCH --nodes=1                       # Never change this
#SBATCH --job-name=SuperSamples         # Give your job a name
#SBATCH --mem=50G                       # Required memory
#SBATCH --output=SuperSamples_%j.log    # Inspect logfile when something crashes, then delete it
#SBATCH --time=24:00:00                 # Wall time
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"
echo "***  Creating SuperSamples for co-assembly             "
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"


########################
### Settings
###
work_folder=work                                         # copied from mainscript.sh
metadata_file_local=$work_folder/metadata_Tutorials.txt  # copied from mainscript.sh
fastq_folder=$work_folder/fastq                        # copied from mainscript.sh step 3
cofastq_folder=$work_folder/cofastq                           # new folder with new fastq-files
metadata_file_coassembly=$work_folder/metadata_Tutorials_coassembly.txt  # new metadata file

##################
### Output folder
###
if [ ! -d $cofastq_folder ]
then
  mkdir -p $cofastq_folder
fi


####################################
### The merging into super-samples
###
module load R/4.3.3
Rscript -e "suppressMessages(library(tidyverse))
args <- commandArgs(trailingOnly = T)
metadata_file_local <- args[1]
fastq_folder <- args[2]
cofastq_folder <- args[3]
metadata_file_coassembly <- args[4]

cat('Reading metadata file...\n')
metadata.tbl <- read_delim(metadata_file_local, delim = '\\t')
file_stem <- str_c(metadata.tbl\$ProjectID, '_', metadata.tbl\$SequencingRunID, '_', metadata.tbl\$SampleID)
super_file_stem <- str_c(metadata.tbl\$ProjectID, '_', metadata.tbl\$SequencingRunID, '_', metadata.tbl\$SuperSampleID)

cat('Merging', length(unique(file_stem)), 'samples into', length(unique(super_file_stem)), 'super-samples:\\n')
for(i in 1:length(file_stem)){
  cat('Filestem', i, 'out of', length(file_stem), '\\n')
  out_file <- file.path(cofastq_folder, str_c(super_file_stem[i], '_unpaired.fastq.gz'))
  if(!file.exists(out_file)){
    cat('  copying to', out_file, '\\n')
    ok <- file.copy(from = file.path(fastq_folder, str_c(file_stem[i], '_unpaired.fastq.gz')),
                    to = out_file)
  } else {
    cat('  appending', out_file, '\\n')
    ok <- file.append(file1 = out_file,
                      file2 = file.path(fastq_folder, str_c(file_stem[i], '_unpaired.fastq.gz')))
  }
  
  out_file <- file.path(cofastq_folder, str_c(super_file_stem[i], '_R1.fastq.gz'))
  if(!file.exists(out_file)){
    cat('  copying to', out_file, '\\n')
    ok <- file.copy(from = file.path(fastq_folder, str_c(file_stem[i], '_R1.fastq.gz')),
                    to = out_file)
  } else {
    cat('  appending', out_file, '\\n')
    ok <- file.append(file1 = out_file,
                      file2 = file.path(fastq_folder, str_c(file_stem[i], '_R1.fastq.gz')))
  }
  
  out_file <- file.path(cofastq_folder, str_c(super_file_stem[i], '_R2.fastq.gz'))
  if(!file.exists(out_file)){
    cat('  copying to', out_file, '\\n')
    ok <- file.copy(from = file.path(fastq_folder, str_c(file_stem[i], '_R2.fastq.gz')),
                    to = out_file)
  } else {
    cat('  appending', out_file, '\\n')
    ok <- file.append(file1 = out_file,
                      file2 = file.path(fastq_folder, str_c(file_stem[i], '_R2.fastq.gz')))
  }
}

metadata_coassembly.tbl <- metadata.tbl %>% 
  select(-SampleID) %>% 
  rename(SampleID = SuperSampleID) %>% 
  select(ProjectID, SequencingRunID, SampleID, everything()) %>% 
  group_by(SampleID) %>% 
  slice(1) %>% 
  mutate(Rawfile_R1 = NA, Rawfile_R2 = NA)
write_delim(metadata_coassembly.tbl, delim = '\\t', file = metadata_file_coassembly)
" $metadata_file_local $fastq_folder $cofastq_folder $metadata_file_coassembly


echo "*** Done making SuperSamples!"