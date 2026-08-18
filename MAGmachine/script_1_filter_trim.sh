#!/bin/sh
r1_in=$1
r2_in=$2
out_folder=$3
file_stem=$4
threads=$5
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"
echo "***  MAGmachine step 1 - filtering and trimming        "
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"


##############
### Settings
###
K=23            # Set to 21 for low quality data
h_dist=1        # Set to  2 for low quality data
Q_trim=20       # Quality limit for 3' end trimming
Q_discard=20    # Discard reads with average Quality below this
trim_left=0     # Trim this many bases off 5' end
trim_right=150  # Trim bases beyond this position
min_len=30      # Discard reads shorter than this
adapters=/mnt/users/larssn/MIDIV/Whole_genome_sequencing/Illumina/bbmap_adapters.fa
bbduk_app="apptainer exec /mnt/users/larssn/MIDIV/Whole_genome_sequencing/apptainer/bbmap:39.13--he5f24ec_1.sif"


##################
### Output files
###
if [ ! -d $out_folder ]
then
  mkdir -p $out_folder
fi
r1_out=$out_folder/$file_stem\_R1.fastq.gz
r2_out=$out_folder/$file_stem\_R2.fastq.gz
unpaired_out=$out_folder/$file_stem\_unpaired.fastq.gz


###############################
### The trimming and filtering
###
$bbduk_app bbduk.sh \
 t=$threads in1=$r1_in in2=$r2_in out1=$r1_out out2=$r2_out outs=$unpaired_out \
 ref=$adapters \
 k=$K ktrim=r mink=11 hdist=$h_dist tpe tbo \
 qtrim=r trimq=$Q_trim \
 ftl=$trim_left \
 maq=$Q_discard \
 minlen=$min_len


echo "*** Done step 1!"