#!/bin/sh
r1_in=$1
r2_in=$2
out_folder=$3
threads=$4
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"
echo "***  MAGmachine step 0 - quality inspection            "
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"

####################
### Settings
###
fastqc_app="apptainer exec /mnt/users/larssn/MIDIV/Whole_genome_sequencing/apptainer/fastqc:0.12.1--hdfd78af_0.sif"


#####################
### The processing
###
if [ ! -d $out_folder ]
then
  mkdir $out_folder
fi
$fastqc_app fastqc \
 --outdir $out_folder \
 --threads $threads \
 --dir $TMPDIR \
 $r1_in $r2_in


####################
### Cleaning
###
rm $out_folder/*.zip


echo "*** Done step 0!"