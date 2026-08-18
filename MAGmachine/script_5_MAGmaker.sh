#!/bin/sh

#SBATCH --ntasks=10                 # 10 threads is fine
#SBATCH --nodes=1
#SBATCH --job-name=MAGmaker
#SBATCH --mem=75G                   # Adjust if oom kill
#SBATCH --output=MAGmaker_%j.log
#SBATCH --time=48:00:00             # May be more if you have MANY bins (thousands)


########################################################################
### After processing reads with mainscript.sh, calling the 4 steps,
### you typically run this script to extract the MAGs.
### There are no array-jobs here, you run this just once.
###
### The first part run checkm2 to find completeness and contamination
### in all bins. This is the biggest part here, and the time it takes
### depends of course on how many bins there are.
###
### Second, dRep is used to de-replicate the bins, and find the MAGs
###
### Third, the MAGs are given a taxonomic assignment, using GTDBTk.
###
### Finally, some R code is used to move all the MAG fasta files to
### the out folder and make a MAG table text file (MAG_table.tsv) in
### same out folder.
########################################################################

##############
### Settings
###
work_folder=work
bins_folder=$work_folder/binning      # folder with all bins from script_5_binning.sh
out_folder=$work_folder/MAGs          # all output will end here
min_completeness=75                   # minimum percent completeness required for MAG (default 75)
max_contamination=25                  # maximum percent contamination required for MAG (default 25)
threads=10
checkm_database="/mnt/databases/checkm2/uniref100.KO.1.dmnd"
gtdbtk_database="/mnt/databases/GTDBTk_r220/release220/"
gtdbtk_mash_sketch="/mnt/databases/GTDBTk_r220/release220/mash/gtdbtk_r220.msh"
checkm2_app="apptainer exec /mnt/users/larssn/MIDIV/Whole_genome_sequencing/apptainer/checkm2:1.0.2--pyh7cba7a3_0.sif"
dRep_app="apptainer exec /mnt/users/larssn/MIDIV/Whole_genome_sequencing/apptainer/drep:3.5.0--pyhdfd78af_0.sif"
gtdbtk_app="apptainer exec /mnt/users/larssn/MIDIV/Whole_genome_sequencing/apptainer/gtdbtk:2.4.0--pyhdfd78af_2.sif"



#####################################################################
### Create folders and rename fasta files with 
### .fa extension to .fasta extension needed by checkm2 and dRep
###
#find $bins_folder -name "*.fa" -exec sh -c 'mv "$0" "$0.fasta"' '{}' \;
if [ ! -d $out_folder ]
then
  mkdir -p $out_folder
fi



#####################
### Running checkm2
###
echo "***************************************************"
echo "***************************************************"
echo "***************************************************"
echo "*** Running Checkm2...                             "
echo "***************************************************"
echo "***************************************************"
echo "***************************************************"
if [ ! -d $out_folder/checkm ]
then
  mkdir -p $out_folder/checkm
fi
$checkm2_app checkm2 predict \
 --extension .fasta \
 --threads $threads \
 --input $bins_folder \
 --output-directory $out_folder/checkm \
 --allmodels \
 --database_path $checkm_database



############################################################
### Converting checkm results to .csv file for dRep input
### Also filtering bins to avoid too long argument list
### to be passed to the apptainer container
###
echo "***************************************************"
echo "***************************************************"
echo "***************************************************"
echo "*** Converting checkm results and filtering...     "
echo "***************************************************"
echo "***************************************************"
echo "***************************************************"
if [ ! -d $out_folder/dRep/quality_bins ]
then
  mkdir -p $out_folder/dRep/quality_bins
fi
module load R/4.3.3
Rscript -e "suppressMessages(library(tidyverse))
args <- commandArgs(trailingOnly = T)
out_folder <- args[1]
bins_folder <- args[2]
min_completeness <- as.numeric(args[3])
max_contamination <- as.numeric(args[4])
checkm.tbl <- suppressMessages(read_delim(file.path(out_folder, 'checkm/quality_report.tsv'), delim = '\\t')) %>%
  mutate(genome = str_c(Name, '.fasta')) %>%
  select(genome, completeness = Completeness_General, contamination = Contamination) %>%
  filter(completeness >= min_completeness) %>%
  filter(contamination <= max_contamination)
cat('*** Found', nrow(checkm.tbl), 'bins of acceptable quality\n')
write_delim(checkm.tbl, delim = ',', file = file.path(out_folder, 'dRep/checkm2dRep.csv'))
OK <- file.copy(from = file.path(bins_folder, checkm.tbl\$genome),
                to = file.path(out_folder, 'dRep/quality_bins', checkm.tbl\$genome))" $out_folder $bins_folder $min_completeness $max_contamination



##################
### Running dRep
###
echo "***************************************************"
echo "***************************************************"
echo "***************************************************"
echo "*** Running dRep...                                "
echo "***************************************************"
echo "***************************************************"
echo "***************************************************"
$dRep_app dRep dereplicate \
 $out_folder/dRep \
 -p $threads \
 -g $out_folder/dRep/quality_bins/*.fasta \
 --genomeInfo $out_folder/dRep/checkm2dRep.csv \
 --completeness $min_completeness \
 --contamination $max_contamination



###################################################
### Running GTDBTk to get taxonomy for the MAGs
###
echo "***************************************************"
echo "***************************************************"
echo "***************************************************"
echo "*** Running GTDBTk...                              "
echo "***************************************************"
echo "***************************************************"
echo "***************************************************"
if [ ! -d $out_folder/gtdbtk ]
then
  mkdir -p $out_folder/gtdbtk
fi
export GTDBTK_DATA_PATH=$gtdbtk_database
$gtdbtk_app gtdbtk classify_wf \
 --genome_dir $out_folder/dRep/dereplicated_genomes \
 --out_dir $out_folder/gtdbtk \
 --cpus $threads \
 --extension fasta \
 --mash_db $gtdbtk_mash_sketch



#################################################
### Summarising the results into MAG_table.tsv
###
module load R/4.3.3
Rscript -e "suppressMessages(library(tidyverse))
args <- commandArgs(trailingOnly = T)
out_folder <- args[1]
checkm.tbl <- suppressMessages(read_delim(file.path(out_folder, 'checkm', 'quality_report.tsv'), delim = '\\t')) %>%
  select(bin_id = Name, checkm2_completeness = Completeness_General, checkm2_contamination = Contamination)
MAG.tbl <- tibble(MAG_file = list.files(file.path(out_folder, 'dRep/dereplicated_genomes'))) %>%
  mutate(MAG_id = str_remove(MAG_file, '.fasta$')) %>%
  left_join(checkm.tbl, by = c('MAG_id' = 'bin_id'))
MAG.tbl <- suppressMessages(read_delim(file.path(out_folder, 'dRep/data_tables', 'Cdb.csv'), delim = ',')) %>%
  select(MAG_file = genome, dRep_cluster = secondary_cluster) %>%
  right_join(MAG.tbl, by = 'MAG_file')
tax.tbl <- NULL
if(file.exists(file.path(out_folder, 'gtdbtk/gtdbtk.bac120.summary.tsv'))){
  tax.tbl <- suppressMessages(read_delim(file.path(out_folder, 'gtdbtk/gtdbtk.bac120.summary.tsv'), delim = '\\t')) %>%
    select(MAG_id = user_genome, GTDB_taxonomy = classification) %>%
    bind_rows(tax.tbl)
}
if(file.exists(file.path(out_folder, 'gtdbtk/gtdbtk.ar53.summary.tsv'))){
  tax.tbl <- suppressMessages(read_delim(file.path(out_folder, 'gtdbtk/gtdbtk.ar53.summary.tsv'), delim = '\\t')) %>%
    select(MAG_id = user_genome, GTDB_taxonomy = classification) %>%
    bind_rows(tax.tbl)
}
if(nrow(tax.tbl) > 0){
  MAG.tbl <- tax.tbl %>%
    right_join(MAG.tbl, by = 'MAG_id')
}
ok <- file.rename(from = file.path(out_folder, '/dRep/dereplicated_genomes', MAG.tbl\$MAG_file),
                  to = file.path(out_folder, MAG.tbl\$MAG_file))
MAG.tbl <- MAG.tbl %>%
  mutate(MAG_file = file.path(out_folder, MAG_file)) %>%
  select(MAG_id, dRep_cluster, checkm2_completeness, checkm2_contamination, everything())
write_delim(MAG.tbl, delim = '\t', file = file.path(out_folder, 'MAG_table.tsv'))
" $out_folder

echo "*** Done MAGmaker!"

