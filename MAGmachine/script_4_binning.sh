#!/bin/sh
contigs_folder=$1
reads_folder=$2
file_stem=$3
out_folder=$4
threads=$5
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"
echo "***  MAGmachine step 4 - binning"
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"


##############
### Settings
###
maxbin_markerset=107
concoct_Kmer_length=4
concoct_read_length=150
seqkit_app="apptainer exec /mnt/users/larssn/MIDIV/Whole_genome_sequencing/apptainer/seqkit:2.9.0--h9ee0642_0.sif"
bowtie2_app="apptainer exec /mnt/users/larssn/MIDIV/Whole_genome_sequencing/apptainer/bowtie2:2.5.4--he96a11b_5.sif"
samtools_app="apptainer exec /mnt/users/larssn/MIDIV/Whole_genome_sequencing/apptainer/samtools:1.9--h91753b0_8.sif"
metabat2_app="apptainer exec /mnt/users/larssn/MIDIV/Whole_genome_sequencing/apptainer/metabat2:2.17--hd498684_0.sif"
maxbin2_app="apptainer exec /mnt/users/larssn/MIDIV/Whole_genome_sequencing/apptainer/maxbin2:2.2.7--he1b5a44_2.sif"
concoct_app="apptainer exec /mnt/users/larssn/MIDIV/Whole_genome_sequencing/apptainer/concoct:1.1.0--py38h7be5676_2.sif"
das_tool_app="apptainer exec /mnt/users/larssn/MIDIV/Whole_genome_sequencing/apptainer/das_tool:1.1.7--r44hdfd78af_1.sif"


###################
### Local files
###
contigs_file=$contigs_folder/$file_stem\_contigs.fasta
r1_in=$reads_folder/$file_stem\_R1.fastq.gz
r2_in=$reads_folder/$file_stem\_R2.fastq.gz
out_out_folder=$out_folder/$file_stem
new_contigs_file=$out_out_folder/$file_stem\_contigs.fna
if [ ! -d $out_out_folder ]
then
  mkdir -p $out_out_folder
fi
module load R/4.3.3



#######################################
### Computing coverages
###
echo "**********************************************************"
echo "**********************************************************"
echo "**********************************************************"
echo "*** Filtering contigs to minimum length 1000"
echo "*** Computing mean coverage per contig..."
echo "**********************************************************"
echo "**********************************************************"
echo "**********************************************************"
$seqkit_app seqkit seq -m 1000 $contigs_file > $new_contigs_file
$bowtie2_app bowtie2-build \
 --threads $threads \
 $new_contigs_file \
 $out_out_folder/$file_stem\_index
$bowtie2_app bowtie2 \
 --threads $threads \
 -x $out_out_folder/$file_stem\_index \
 -1 $r1_in \
 -2 $r2_in \
| $samtools_app samtools view -b --threads $threads - \
| $samtools_app samtools sort --threads $threads - > $out_out_folder/$file_stem.bam
$metabat2_app jgi_summarize_bam_contig_depths \
 --outputDepth $out_out_folder/$file_stem\_coverage.txt \
 $out_out_folder/$file_stem.bam


#############################
### Binning with metabat2
###
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"
echo "*** Binning with metabat2...                           "
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"
$metabat2_app metabat2 \
 --inFile $new_contigs_file \
 --abdFile $out_out_folder/$file_stem\_coverage.txt \
 --minContig 1500 \
 --outFile $out_out_folder/$file_stem\_metabat
Rscript -e "suppressMessages(library(tidyverse))
suppressMessages(library(microseq))
args <- commandArgs(trailingOnly = T)
out_out_folder <- args[1]
b.files <- list.files(out_out_folder, pattern = 'metabat', full.names = T)
ctg.tbl <- NULL
for(i in 1:length(b.files)){
  cat('Reading bin', i, 'out of', length(b.files), '\n')
  ctg.tbl <- readFasta(b.files[i]) %>%
    select(Header) %>%
    mutate(bin = basename(b.files[i])) %>%
    mutate(bin = str_remove(bin, '.fa')) %>%
    bind_rows(ctg.tbl)
}
write_delim(ctg.tbl, file = file.path(out_out_folder, 'metabat_ctg2bin.tsv'), delim = '\t', col_names = F)
" $out_out_folder


##########################
### Binning with maxbin2
###
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"
echo "*** Binning with MaxBin2...                            "
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"
awk 'NR > 1 {print $1"\t"$3}' $out_out_folder/$file_stem\_coverage.txt > $out_out_folder/$file_stem\_cover.txt
$maxbin2_app run_MaxBin.pl \
 -thread $threads \
 -min_contig_length 1000 \
 -markerset $maxbin_markerset \
 -contig $new_contigs_file \
 -abund $out_out_folder/$file_stem\_cover.txt \
 -out $out_out_folder/$file_stem\_maxbin
Rscript -e "suppressMessages(library(tidyverse))
suppressMessages(library(microseq))
args <- commandArgs(trailingOnly = T)
out_out_folder <- args[1]
b.files <- list.files(out_out_folder, pattern = 'maxbin\\\.[0-9]+\\\.fasta', full.names = T)
ctg.tbl <- NULL
for(i in 1:length(b.files)){
  cat('Reading bin', i, 'out of', length(b.files), '\n')
  ctg.tbl <- readFasta(b.files[i]) %>%
    select(Header) %>%
    mutate(bin = basename(b.files[i])) %>%
    mutate(bin = str_remove(bin, '.fasta')) %>%
    bind_rows(ctg.tbl)
}
write_delim(ctg.tbl, file = file.path(out_out_folder, 'maxbin_ctg2bin.tsv'), delim = '\t', col_names = F)
" $out_out_folder


###########################
### Binning with concoct
###
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"
echo "*** Binning with ConCoct...                            "
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"
$concoct_app concoct \
 --composition_file $new_contigs_file \
 --coverage_file $out_out_folder/$file_stem\_cover.txt \
 --basename $out_out_folder/$file_stem\_concoct \
 --length_threshold 1000 \
 --kmer_length $concoct_Kmer_length \
 --read_length $concoct_read_length \
 --threads $threads
Rscript -e "suppressMessages(library(tidyverse))
suppressMessages(library(microseq))
args <- commandArgs(trailingOnly = T)
out_out_folder <- args[1]
file_stem <- args[2]
concoct.tbl <- suppressMessages(read_delim(file.path(out_out_folder, str_c(file_stem, '_concoct_clustering_gt1000.csv')), delim = ','))
contigs.tbl <- readFasta(file.path(out_out_folder, str_c(file_stem, '_contigs.fna'))) %>%
  inner_join(concoct.tbl, by = c('Header' = 'contig_id'))
ubins <- sort(unique(contigs.tbl\$cluster_id))
cat('ConCoct produced', length(ubins), 'bins\n')
for(i in 1:length(ubins)){
  cat('*** writing bin', ubins[i], 'to FASTA file\n')
  bin.tbl <- contigs.tbl %>%
    filter(cluster_id == ubins[i])
  writeFasta(bin.tbl, out.file = file.path(out_out_folder, str_c(file_stem, '_concoct.', ubins[i], '.fasta')))
}
concoct.tbl %>%
  mutate(cluster_id = str_c(file_stem, '_concoct.', cluster_id)) %>%
  write_delim(file = file.path(out_out_folder, 'concoct_ctg2bin.tsv'), delim = '\t', col_names = F)
" $out_out_folder $file_stem



######################################
### Ensemble binning with DAS_Tool
###
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"
echo "*** Ensemble binning the three outputs with DAS Tool..."
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"
$das_tool_app DAS_Tool \
 --write_bins \
 --threads $threads \
 -i $out_out_folder/metabat_ctg2bin.tsv,$out_out_folder/maxbin_ctg2bin.tsv,$out_out_folder/concoct_ctg2bin.tsv \
 -l metabat,maxbin,concoct \
 -c $out_out_folder/$file_stem\_contigs.fna \
 -o $out_out_folder/DASTool
mv $out_out_folder/DASTool_DASTool_bins/*.fa $out_folder
for file in $out_folder/*.fa;
do
    mv -- "$file" "${file%.fa}.fasta"
done



##########################################
### Cleaning
###
echo "***********************************************************"
echo "***********************************************************"
echo "***********************************************************"
echo "*** Cleaning...                                            "
echo "***********************************************************"
echo "***********************************************************"
echo "***********************************************************"
rm $out_out_folder/*_contigs.fna
rm $out_out_folder/*_coverage.txt
rm $out_out_folder/*_cover.txt
rm $out_out_folder/*_index.*
rm $out_out_folder/*_ctg2bin.tsv
rm $out_out_folder/*.bam
rm $out_out_folder/*_maxbin.[lmnst]*
rm $out_out_folder/*_maxbin*marker.fasta
rm $out_out_folder/*_maxbin*out*
rm $out_out_folder/*_concoct_*
rm $out_out_folder/DASTool_proteins*
rm $out_out_folder/DASTool_DASTool_contig2bin.tsv
rm $out_out_folder/DASTool_DASTool.log
rm $out_out_folder/DASTool.seqlength
rm -r $out_out_folder/DASTool_DASTool_bins
echo "*** Done!"
