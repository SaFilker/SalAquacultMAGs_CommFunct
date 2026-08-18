#!/bin/sh
in_folder=$1
file_stem=$2
host_index=$3
threads=$4
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"
echo "***  MAGmachine step 2 - host decontamination          "
echo "*******************************************************"
echo "*******************************************************"
echo "*******************************************************"


#############
### Settings
###
bowtie2_app="apptainer exec /mnt/users/larssn/MIDIV/Whole_genome_sequencing/apptainer/bowtie2:2.5.4--he96a11b_5.sif"
samtools_app="apptainer exec /mnt/users/larssn/MIDIV/Whole_genome_sequencing/apptainer/samtools:1.9--h91753b0_8.sif"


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
r1_out=$in_folder/$file_stem\_decontaminated_R1.fastq.gz
r2_out=$in_folder/$file_stem\_decontaminated_R2.fastq.gz
unpaired_out=$in_folder/$file_stem\_decontaminated_unpaired.fastq.gz


#####################
### The paired reads
###
$bowtie2_app bowtie2 \
 --threads $threads \
 --very-sensitive \
 -x $host_index \
 -1 $r1_in \
 -2 $r2_in \
| $samtools_app samtools view --threads $threads -b - \
| $samtools_app samtools fastq -1 $r1_out -2 $r2_out -f 12 -


#######################
### The unpaired reads
###
$bowtie2_app bowtie2 \
 --threads $threads \
 --very-sensitive \
 -x $host_index \
 -U $unpaired_in \
| $samtools_app samtools view --threads $threads -b - \
| $samtools_app samtools fastq -0 $unpaired_out -f 4 -


###################
### Postprocessing
###
mv $r1_out $r1_in
mv $r2_out $r2_in
mv $unpaired_out $unpaired_in


echo "*** Done step 2!"