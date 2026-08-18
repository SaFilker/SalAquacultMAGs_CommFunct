#!/bin/sh

# #SBATCH --array=1-6                                # one job per sample
#SBATCH --ntasks=10
#SBATCH --nodes=1
#SBATCH --job-name=MAGcoverage
#SBATCH --mem=50G 
#SBATCH --output=coverage_log/MAGcoverage_%j_%a.log  # never change this!
#SBATCH --time=24:00:00

########################################################################
### Code for computing the coverage for each MAG in each sample.
### It has been divided into 3 parts:
### PART 1 - first run this once, NO ARRAY JOBS
### PART 2 - then run this with one array job per sample (NOT per MAG)
### PART 3 - finally, run this once, NO ARRAY JOBS
###
### The end result is the file MAG_coverages.tsv in the $out_folder
###
### NOTE: In PART 2 the log-files from each array job needs to be read,
### to collect information on how many reads that mapped.
### For this reason, leave the --output statement above as it is!
### Remember to delete old log-file before you re-run!
########################################################################

##############
### Settings
###
work_folder=work
fastq_folder=$work_folder/fastq
metadata_file_local=$work_folder/metadata_Tutorials.txt
MAG_folder=$work_folder/MAGs
out_folder=$work_folder/coverage
threads=10
bowtie2_app="apptainer exec /mnt/users/larssn/MIDIV/Whole_genome_sequencing/apptainer/bowtie2:2.5.4--he96a11b_5.sif"
samtools_app="apptainer exec /mnt/users/larssn/MIDIV/Whole_genome_sequencing/apptainer/samtools:1.9--h91753b0_8.sif"
metabat2_app="apptainer exec /mnt/users/larssn/MIDIV/Whole_genome_sequencing/apptainer/metabat2:2.17--hd498684_0.sif"

###################
### Initializing
###
if [ ! -d $out_folder ]
then
  mkdir -p $out_folder
fi
if [ ! -d coverage_log ]
then
  mkdir -p coverage_log
fi
module load R/4.3.3



###############################################################
### PART 1 - The MAG contigs.
###
### NB! Run this ONLY ONCE, before you start the array jobs!
### Comment out this after that.
###
echo "***************************************************"
echo "***************************************************"
echo "***************************************************"
echo "*** Read the MAGs, and find the distinct contigs   "
echo "*** NB! Run this only once (no array jobs)         "
echo "***************************************************"
echo "***************************************************"
echo "***************************************************"
Rscript -e "suppressMessages(library(tidyverse))
suppressMessages(library(microseq))
args <- commandArgs(trailingOnly = T)
MAG_folder <- args[1]
out_folder <- args[2]
MAG_files <- list.files(MAG_folder, pattern = '.fasta$|.fa$|.fna$', full.names = T)
cat('*** Found ', length(MAG_files), ' MAG files...\n')
MAG_contigs.tbl <- NULL
for(i in 1:length(MAG_files)){
  cat('***   reading MAG ', i, '\n')
  MAG_contigs.tbl <- readFasta(MAG_files[i]) %>%
    mutate(MAG_id = str_remove_all(basename(MAG_files[i]), '.fasta$|.fa$|.fna$')) %>%
    select(MAG_id, Header, Sequence) %>%
    bind_rows(MAG_contigs.tbl)
}
MAG_contigs.tbl %>%
  distinct(Header, .keep_all = T) %>%
  writeFasta(out.file = file.path(out_folder, 'all_MAG_contigs.fasta'))
MAG_contigs.tbl %>%
  select(MAG_id, contig_id = Header) %>%
  write_delim(delim = '\t', file = file.path(out_folder, 'MAG_contigs.tsv'))" $MAG_folder $out_folder
echo "*** ...building bowtie2 index..."
$bowtie2_app bowtie2-build \
 --threads $threads \
 $out_folder/all_MAG_contigs.fasta \
 $out_folder/all_MAG_contigs_index

rm $out_folder/all_MAG_contigs.fasta
echo "*** Done PART 1 of MAGcoverage!"
###
### PART 1 ends here
###############################################



# ###############################################
# ### PART 2 - The coverage computations.
# ###
# ### This code chunk is run under array-jobs,
# ### one job per sample.
# ###
# echo "***************************************************"
# echo "***************************************************"
# echo "***************************************************"
# echo "*** Computes coverage for sample $SLURM_ARRAY_TASK_ID"
# echo "*** NB! Run this with array jobs                   "
# echo "***************************************************"
# echo "***************************************************"
# echo "***************************************************"
# 
# ###########################
# ### Reading the metadata
# ###
# ProjectID_column=$(awk -F"\t" 'NR==1{for(i=1;i<=NF;i++){f[$i] = i}}{print $(f["ProjectID"])}' $metadata_file_local)
# SequencingRunID_column=$(awk -F"\t" 'NR==1{for(i=1;i<=NF;i++){f[$i] = i}}{print $(f["SequencingRunID"])}' $metadata_file_local)
# SampleID_column=$(awk -F"\t" 'NR==1{for(i=1;i<=NF;i++){f[$i] = i}}{print $(f["SampleID"])}' $metadata_file_local)
# line=$(($SLURM_ARRAY_TASK_ID+1))
# ProjectID=$(echo $ProjectID_column | awk -vidx=$line '{print $idx}')
# SequencingRunID=$(echo $SequencingRunID_column | awk -vidx=$line '{print $idx}')
# SampleID=$(echo $SampleID_column | awk -vidx=$line '{print $idx}')
# file_stem=$ProjectID\_$SequencingRunID\_$SampleID
# 
# #############################################
# ### Mapping reads to all contigs
# ###
# echo "*** Mapping reads...                               "
# echo "*** from file-stem $file_stem"
# echo "*** against all contigs...                         "
# echo "***************************************************"
# echo "***************************************************"
# echo "***************************************************"
# $bowtie2_app bowtie2 \
#  --threads $threads \
#  -x $out_folder/all_MAG_contigs_index \
#  -1 $fastq_folder/$file_stem\_R1.fastq.gz \
#  -2 $fastq_folder/$file_stem\_R2.fastq.gz \
# | $samtools_app samtools view -b --threads $threads - \
# | $samtools_app samtools sort --threads $threads - > $work_folder/$file_stem.bam
# 
# echo "*** ...computing coverages...                     "
# $metabat2_app jgi_summarize_bam_contig_depths \
#  --outputDepth $out_folder/$file_stem\_coverage.txt \
#  $work_folder/$file_stem.bam
# 
# echo "*** ...reading log-file...                        "
# Rscript -e "suppressMessages(library(tidyverse))
# args <- commandArgs(trailingOnly = T)
# file_stem <- args[1]
# array_job <- args[2]
# out_folder <- args[3]
# log.files <- list.files('coverage_log', pattern = 'MAGcoverage', full.names = T)
# log.file <- log.files[str_which(log.files, str_c('_', array_job, '.log'))]
# if(length(log.file) != 1) stop('Cannot find unique log-file for array job', array_job)
# lines <- readLines(log.file)
# line.rate <- lines[str_which(lines, 'overall alignment rate')]
# rate <- word(line.rate, 1) %>%
#   writeLines(con = str_c(out_folder, '/', file_stem, '_mapped_percentage.txt'))" $file_stem $SLURM_ARRAY_TASK_ID $out_folder
# 
# rm $work_folder/$file_stem.bam
# echo "*** Done PART 2 of MAGcoverage!"
# ###
# ### PART 2 ends here
# ################################################




# ################################################
# ### PART 3 - The coverage table.
# ###
# ### Reading the coverage results and creating
# ### the coverage table.
# ### NB! Run this only once, after the coverage
# ### computations.
# ###
# echo "***************************************************"
# echo "***************************************************"
# echo "***************************************************"
# echo "*** Read the coverage results and compute coverage "
# echo "*** per MAG, and arrange it into a table           "
# echo "*** NB! Run this only once (no array jobs)         "
# echo "***************************************************"
# echo "***************************************************"
# echo "***************************************************"
# Rscript -e "suppressMessages(library(tidyverse))
# args <- commandArgs(trailingOnly = T)
# meta_file <- args[1]
# out_folder <- args[2]
# meta.tbl <- suppressMessages(read_delim(meta_file, delim = '\t'))
# MAG_contigs.tbl <- suppressMessages(read_delim(file.path(out_folder, 'MAG_contigs.tsv')))
# MAG_coverage.tbl <- NULL
# MAG_mapping_fraction.tbl <- meta.tbl %>%
#   select(SampleID) %>%
#   mutate(mapping_fraction = 0.0)
# for(i in 1:nrow(meta.tbl)){
#   file.stem <- str_c(meta.tbl\$ProjectID[i], '_', meta.tbl\$SequencingRunID[i], '_', meta.tbl\$SampleID[i])
#   cat('*** coverages for sample', file.stem, '\n')
#   cov.tbl <- suppressMessages(read_delim(file.path(out_folder, str_c(file.stem, '_coverage.txt')))) %>%
#     select(contig_id = contigName, length = contigLen, coverage = totalAvgDepth) %>%
#     mutate(lc = length * coverage) %>%
#     right_join(MAG_contigs.tbl, by = 'contig_id') %>%
#     mutate(length = if_else(is.na(length), 0, length)) %>%
#     mutate(lc = if_else(is.na(lc), 0, lc)) %>%
#     group_by(MAG_id) %>%
#     summarise(coverage = sum(lc) / sum(length))
#   colnames(cov.tbl) <- c('MAG_id', meta.tbl\$SampleID[i])
#   if(is.null(MAG_coverage.tbl)){
#     MAG_coverage.tbl <- cov.tbl
#   } else {
#     MAG_coverage.tbl <- full_join(MAG_coverage.tbl, cov.tbl, by = 'MAG_id')
#   }
#   MAG_mapping_fraction.tbl\$mapping_fraction[i] <- readLines(file.path(out_folder, str_c(file.stem, '_mapped_percentage.txt'))) %>%
#     str_remove('%') %>%
#     as.numeric()
# }
# MAG_coverage.tbl <- MAG_coverage.tbl %>%
#   mutate(across(-1, ~if_else(is.na(.), 0, .)))
# write_delim(MAG_coverage.tbl, delim = '\t', file = file.path(out_folder, 'MAG_coverages.tsv'))
# MAG_mapping_fraction.tbl <- MAG_mapping_fraction.tbl %>%
#   mutate(mapping_fraction = mapping_fraction / 100)
# write_delim(MAG_mapping_fraction.tbl, delim = '\t', file = file.path(out_folder, 'MAG_mapping_fraction.tsv'))
# " $metadata_file_local $out_folder
# 
# ######################
# ### Cleaning
# ###
# rm $out_folder/all_MAG_contigs_index.*
# rm $out_folder/MAG_contigs.tsv
# echo "*** Done with MAGcoverage!"

