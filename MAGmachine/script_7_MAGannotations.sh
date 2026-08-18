#!/bin/sh

# #SBATCH --array=1-96%10                   # one job per MAG
#SBATCH --ntasks=10
#SBATCH --nodes=1
#SBATCH --job-name=MAGannotations
#SBATCH --mem=50G
#SBATCH --output=MAGannotations_%j_%a.log
#SBATCH --time=24:00:00


###################
### Settings
###
work_folder=work
MAG_folder=$work_folder/MAGs          # MAGs are here
out_folder=$work_folder/annotations   # this folder must NOT exist (!)
min_contig_size=1000                  # see script_5_binning.sh
threads=10

###################
### Initializing
###
if [ ! -d $out_folder ]
then
  mkdir -p $out_folder
fi
module load R/4.3.3



# ##########################################################
# ### PART 1 - Annotations of each MAG
# ###
# ### Use one array job for each MAG.
# ### The output from this are folder DRAM1, DRAM2,...
# ### in the $out_folder.
# ### After this is done, run PART 2 below.
# ###
# echo "***************************************************"
# echo "***************************************************"
# echo "***************************************************"
# echo "*** Annotating MAGs                                "
# echo "*** This job annotates MAG $SLURM_ARRAY_TASK_ID    "
# echo "***************************************************"
# echo "***************************************************"
# echo "***************************************************"
# Rscript -e "args <- commandArgs(trailingOnly = T)
# MAG_folder <- args[1]
# out_folder <- args[2]
# array_job <- as.numeric(args[3])
# MAG.files <- list.files(MAG_folder, pattern = '.fasta')
# cat('Found ', length(MAG.files), ' MAG files in ', MAG_folder, '\n')
# tmp.folder <- file.path(out_folder, paste0('MAG', array_job))
# ok <- dir.create(tmp.folder)
# cat('Copying MAG file ', file.path(MAG_folder, MAG.files[array_job]), '\n')
# ok <- file.copy(from = file.path(MAG_folder, MAG.files[array_job]),
#                 to = file.path(tmp.folder, MAG.files[array_job]))
# " $MAG_folder $out_folder $SLURM_ARRAY_TASK_ID
# 
# module load Miniconda3/4.9.2
# eval "$(conda shell.bash hook)"
# conda activate /net/fs-2/scale/OrionStore/Orion/conda/CIGENE/DRAM_1.5
# 
# tmp_folder=$out_folder/MAG$SLURM_ARRAY_TASK_ID
# out_out_folder=$out_folder/DRAM$SLURM_ARRAY_TASK_ID
# DRAM.py annotate \
#  --input_fasta "$tmp_folder/*.fasta" \
#  --output_dir $out_out_folder \
#  --min_contig_size $min_contig_size \
#  --threads $threads
# 
# conda deactivate
# rm -r $out_folder/MAG$SLURM_ARRAY_TASK_ID
# echo "*** Done PART 1!"
# ###
# ### PART 1 ends here
# ###############################################################



##################################################
### PART 2 - Collecting results for all MAGs
###
### This part you run once, NO ARRAY JOBS!
### You must have have completed PART 1 first...
###
echo "***************************************************"
echo "***************************************************"
echo "***************************************************"
echo "*** Collecting results for all MAGs and running    "
echo "*** the distillation                               "
echo "***************************************************"
echo "***************************************************"
echo "***************************************************"
if [ ! -d $out_folder/genbank ]
then
  mkdir -p $out_folder/genbank
fi
Rscript -e "suppressMessages(library(tidyverse))
suppressMessages(library(microseq))
args <- commandArgs(trailingOnly = T)
out_folder <- args[1]
cat('Listing folders in', out_folder, '...')
dram.dirs <- list.dirs(out_folder, recursive = F)
dram.dirs <- dram.dirs[str_which(dram.dirs, 'DRAM')]
cat('found', length(dram.dirs), 'DRAM folders\n')
annotation.tbl <- NULL
genes.fna <- NULL
genes.faa <- NULL
scaffolds.fna <- NULL
genes.gff <- NULL
rrnas.tbl <- NULL
trnas.tbl <- NULL
for(i in 1:length(dram.dirs)){
  cat('Reading results in folder ', dram.dirs[i], '...\n')
  if(file.exists(file.path(dram.dirs[i], 'annotations.tsv'))){
    annotation.tbl <- suppressMessages(read_delim(file.path(dram.dirs[i], 'annotations.tsv'))) %>%
      bind_rows(annotation.tbl)
  } else {
    cat('Found no annotations.tsv in', dram.dirs[i], '\n')
  }
  if(file.exists(file.path(dram.dirs[i], 'genes.fna'))){
    genes.fna <- readFasta(file.path(dram.dirs[i], 'genes.fna')) %>%
      bind_rows(genes.fna)
  } else {
    cat('Found no genes.fna in', dram.dirs[i], '\n')
  }
  if(file.exists(file.path(dram.dirs[i], 'genes.faa'))){
    genes.faa <- readFasta(file.path(dram.dirs[i], 'genes.faa')) %>%
      bind_rows(genes.faa)
  }else {
    cat('Found no genes.faa in', dram.dirs[i], '\n')
  }
  if(file.exists(file.path(dram.dirs[i], 'scaffolds.fna'))){
    scaffolds.fna <- readFasta(file.path(dram.dirs[i], 'scaffolds.fna')) %>%
      bind_rows(scaffolds.fna)
  } else {
    cat('Found no scaffolds.fna in', dram.dirs[i], '\n')
  }
  if(file.exists(file.path(dram.dirs[i], 'genes.gff'))){
    genes.gff <- readGFF(file.path(dram.dirs[i], 'genes.gff')) %>%
      bind_rows(genes.gff)
  } else {
    cat('Found no genes.gff in', dram.dirs[i], '\n')
  }
  if(file.exists(file.path(dram.dirs[i], 'rrnas.tsv'))){
    rrnas.tbl <- suppressMessages(read_delim(file.path(dram.dirs[i], 'rrnas.tsv'))) %>%
      bind_rows(rrnas.tbl)
  } else {
    cat('Found no rrnas.tsv in', dram.dirs[i], '\n')
  }
  if(file.exists(file.path(dram.dirs[i], 'trnas.tsv'))){
    trnas.tbl <- suppressMessages(read_delim(file.path(dram.dirs[i], 'trnas.tsv'))) %>%
      bind_rows(trnas.tbl)
  } else {
    cat('Found no trnas.tsv in', dram.dirs[i], '\n')
  }
  gbk.files <- list.files(str_c(dram.dirs[i], '/genbank'), pattern = '.gbk')
  ok <- file.copy(from = file.path(dram.dirs[i], str_c('genbank/', gbk.files)),
                  to = file.path(out_folder, str_c('genbank/', gbk.files)))
}
writeFasta(genes.fna, out.file = file.path(out_folder, 'genes.fna'))
writeFasta(genes.faa, out.file = file.path(out_folder, 'genes.faa'))
writeFasta(scaffolds.fna, out.file = file.path(out_folder, 'scaffolds.fna'))
writeGFF(genes.gff, out.file = file.path(out_folder, 'genes.gff'))
write_delim(trnas.tbl, delim = '\\t', file = file.path(out_folder, 'trnas.tsv'))
if(!is.null(rrnas.tbl)) write_delim(rrnas.tbl, delim = '\\t', file = file.path(out_folder, 'rrnas.tsv'))
cn <- colnames(annotation.tbl)
cn[1] <- ' '
colnames(annotation.tbl) <- cn
write_delim(annotation.tbl, delim = '\\t', file = file.path(out_folder, 'annotations.tsv'), na = '')" $out_folder

echo "*** Distillation..."
module load Miniconda3/4.9.2
eval "$(conda shell.bash hook)"
conda activate /net/fs-2/scale/OrionStore/Orion/conda/CIGENE/DRAM_1.5

DRAM.py distill \
 --input_file $out_folder/annotations.tsv \
 --output_dir $out_folder/distills \
 --trna_path $out_folder/trnas.tsv \
 --rrna_path $out_folder/rrnas.tsv

conda deactivate
echo "*** Done MAGannotations!"

