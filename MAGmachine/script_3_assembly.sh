#!/bin/sh
in_folder=$1
file_stem=$2
out_folder=$3
threads=$4
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"
echo "***  MAGmachine step 3 - assembly                      "
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"


###############
### Settings
###
spades_memory=250    # increase this if needed, must correspond to --mem=  in mainscript.sh header
spades_app="apptainer exec /mnt/users/larssn/MIDIV/Whole_genome_sequencing/apptainer/spades:4.0.0--haf24da9_4.sif"


##################
### Input files
###
r1_in=$in_folder/$file_stem\_R1.fastq.gz
r2_in=$in_folder/$file_stem\_R2.fastq.gz
unpaired_in=$in_folder/$file_stem\_unpaired.fastq.gz


##################
### Output files
###
if [ ! -d $out_folder ]
then
  mkdir -p $out_folder
fi
out_tmp=$out_folder/tmp_$file_stem
if [ ! -d $out_tmp ]
then
  mkdir -p $out_tmp
fi


###################
### The assembly
###
$spades_app metaspades.py \
 -o $out_tmp \
 --tmp-dir $out_tmp \
 --memory $spades_memory \
 --threads $threads \
 --only-assembler \
 --pe-1 1 $r1_in --pe-2 1 $r2_in --pe-s 1 $unpaired_in    # NOTE: You may omit $unpaired_in if it is very small
 

#####################
### Post-processing
###
cp $out_tmp/contigs.fasta $out_folder/$file_stem\_contigs.fasta


echo "*** Done step 4!"