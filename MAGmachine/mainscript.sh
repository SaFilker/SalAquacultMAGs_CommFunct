#!/bin/sh

#SBATCH --array=1-6                     # The samples to process
#SBATCH --ntasks=20                     # Threads. Use 20 for assembly, 10 otherwise
#SBATCH --nodes=1                       # Never change this
#SBATCH --job-name=MAGmachine           # Give your job a name
#SBATCH --mem=250G                       # Use 250G or more for assembly, <100 otherwise
#SBATCH --output=MAGmachine_%j_%a.log   # Inspect logfile when something crashes, then delete it
#SBATCH --time=24:00:00                 # With huge data set sassembly may take more than 24 hours. Consider sigma2!


#############################################################################################################
### Settings
### You need to edit the input required in this section.
### The work_folder is where all output ends up. There is a lot of output! You typically use a folder 
### under you $SCRATCH folder for this, or some project folder with plenty of disk space.
### The rawdata_folder is where your fastq files are found. No ouput is directed here.
### The metadata_file must be inside the rawdata_folder, and must be an excel file that follows the
### MiDiv standard from summer 2022. For this pipeline it must contain the columns:
### ProjectID
### SequencingRunID
### SampleID
### Rawfile_R1
### Rawfile_R2
### If you want to do a co-assembly, it must also contain the column indicating sample grouping:
### SuperSampleID
###
### Note that in this script the metadata_file is copied to a local text file metadata_file_local,
### and this is the file actually used. In this script metadata_file refers to the original 
### excel-file, while metadata_file_local refers to the text-file copy. After the first run of 
### this script you may comment out the R-part where the Excel-file is read.
### 
### This script calls a number of other scripts, in a fixed order, see below.
### Instead of running the entire pipeline for all samples, it is best to:
### 1) Run steps 1, and 2 for all samples. Use 10 threads and 50GB memory. You may omit step 2 for environmental samples.
### 2) Runs step 3 (assembly) only for all samples. Use 20 threads and 250GB memory or more. After this step,
###    delete all the tmp-folders, one for each sample. This is the bottleneck step!
### 3) Run step 4 for all samples, again using 10 threads and 50GB memory again.
### Comment in/out the call to the other scripts to achieve this.
### The step 0 script will only produce some fastqc reports you may inspect, this is not required.
###
work_folder=work                                       # All output (a lot!) will end up here
rawdata_folder=/mnt/smb/KBM_MIDIVlab/Rawdata/Whole_genome_sequencing/Illumina/20221030_metagenomeTutorial  # Raw fastq files are here
metadata_file=$rawdata_folder/metadata_Tutorials.xlsx                # Excel file in rawdata_folder/
metadata_file_local=$work_folder/metadata_Tutorials.txt              # Local copy in plain text format will be written here
# metadata_file_local=$work_folder/metadata_Tutorials_coassembly.txt              # Local copy in plain text format will be written here
threads=20
human_index=/mnt/users/larssn/MIDIV/Whole_genome_sequencing/hostgenomes/bowtie2/human_genome    # only used for samples from humans
# salmon_index=/mnt/users/larssn/MIDIV/Whole_genome_sequencing/hostgenomes/bowtie2/salmon_genome  # only used for samples from salmon
# mouse_index=/mnt/users/larssn/MIDIV/Whole_genome_sequencing/hostgenomes/bowtie2/mouse_genome  # only used for samples from mouse


#############################
### The work folder
### Never comment out this!
###
if [ ! -d $work_folder ]
then
  mkdir $work_folder
fi

#########################################################################################
### The metadata table
### If the $metadata_file is a proper Excel-file, there should be no need to edit here.
### The first part below is some R code to read the excel-file and write its content
### to a local text-file before proceeding.
### You typically do this only the first time you run this script, and then you
### comment out the code chunk below.
###
module load R/4.3.3
Rscript -e "a <- commandArgs(trailingOnly = T)
if(!file.exists(a[2])){
  cat('***********************************************************************************\n')
  cat('Reading excel-file ', a[1], ' with metadata...\nwriting to text-file ', a[2], '\n')
  cat('***********************************************************************************\n')
  tb <- readxl::read_excel(a[1])
  write.table(tb, file = a[2], sep = '\\t', quote = F, row.names = F)
}" $metadata_file $metadata_file_local

#########################################
### Reading the metadata file into shell.
### Never comment out this!
###
ProjectID_column=$(awk -F"\t" 'NR==1{for(i=1;i<=NF;i++){f[$i] = i}}{print $(f["ProjectID"])}' $metadata_file_local)
SequencingRunID_column=$(awk -F"\t" 'NR==1{for(i=1;i<=NF;i++){f[$i] = i}}{print $(f["SequencingRunID"])}' $metadata_file_local)
SampleID_column=$(awk -F"\t" 'NR==1{for(i=1;i<=NF;i++){f[$i] = i}}{print $(f["SampleID"])}' $metadata_file_local)
Rawfile_R1_column=$(awk -F"\t" 'NR==1{for(i=1;i<=NF;i++){f[$i] = i}}{print $(f["Rawfile_R1"])}' $metadata_file_local)
Rawfile_R2_column=$(awk -F"\t" 'NR==1{for(i=1;i<=NF;i++){f[$i] = i}}{print $(f["Rawfile_R2"])}' $metadata_file_local)

#############################################
### Picking the metadata for this array-job
### Never comment out this!
###
line=$(($SLURM_ARRAY_TASK_ID+1))
ProjectID=$(echo $ProjectID_column | awk -vidx=$line '{print $idx}')
SequencingRunID=$(echo $SequencingRunID_column | awk -vidx=$line '{print $idx}')
SampleID=$(echo $SampleID_column | awk -vidx=$line '{print $idx}')
file_stem=$ProjectID\_$SequencingRunID\_$SampleID
Rawfile_R1=$rawdata_folder/$(echo $Rawfile_R1_column | awk -vidx=$line '{print $idx}')
Rawfile_R2=$rawdata_folder/$(echo $Rawfile_R2_column | awk -vidx=$line '{print $idx}')



#####################################################################
### STEP 0 - quality inspection (not required).
### Arguments
### 1) R1 fastq file
### 2) R2 fastq file
### 3) Output folder
### 4) Number of threads
###
### You may omit this step, just comment out the line below.
###
# ./script_0_quality_inspection.sh $Rawfile_R1 $Rawfile_R2 $work_folder/quality_inspection $threads


#####################################################################
### STEP 1 - quality filtering, and inspection again.
### Arguments
### 1) R1 fastq file
### 2) R2 fastq file
### 3) Output folder
### 4) File stem, unique to each sample
### 5) Number of threads
###
### This step is required, but if already done, just comment out ./script_1_filtering_trim.sh...
###
# ./script_1_filter_trim.sh $Rawfile_R1 $Rawfile_R2 $work_folder/fastq $file_stem $threads


#################################################################################
### STEP 2 - de-contamination.
### This is needed for metagenomes frome some host organism.
### Not required for environmental samples, but you may still include it.
### Arguments:
### 1) Input folder (the output folder from STEP 1)
### 2) File stem for fastq files
### 3) Host bowtie2 index
### 4) Number of threads
###
### Comment in if data are from human or salmon.
### Remember to also comment in the proper index above, under Settings.
###
### The call to ./script_0_quality_inspection.sh... may be omitted,
### it will just produce fastq reports for all files.
###
# ./script_2_decontaminate.sh $work_folder/fastq $file_stem $human_index $threads
# ./script_0_quality_inspection.sh $work_folder/fastq/$file_stem\_R1.fastq.gz $work_folder/fastq/$file_stem\_R2.fastq.gz $work_folder/fastq $threads



##################################################################################################
### STEP 3 - assembly.
### Arguments:
### 1) Input folder (typically the ouput folder from STEP 2)
### 2) File stem for fastq files
### 3) Output folder
### 4) Number of threads
###
### This step is required, but if already done, just comment out ./script_3_assembly.sh...
### Below we also have an alternative line for co-assembly. The only difference is the names
### of input/outout folders.
### NOTE 1: To do a co-assembly, you need to FIRST run the script_super_samples.sh in order
### to merge samples into super-samples, and get a new metadata table file. You then use
### this new metadata file here, and each super-sample is processed as before here.
###
### NOTE 2: You need to increase the number of threads and the memory in the header of this file
### in order to run the assembly. Use 20 threads and at least 250GB of memory. Also increase wall time
### since this may take some time!
###
./script_3_assembly.sh $work_folder/fastq $file_stem $work_folder/assembly $threads
# ./script_3_assembly.sh $work_folder/super_samples $file_stem $work_folder/coassembly $threads


#####################################################################################
### STEP 4 - binning.
### Arguments:
### 1) Folder with contigs from STEP 3
### 2) Folder with reads from STEP 1 and/or 2
### 3) File stem for fastq files
### 4) Output folder
### 5) Number of threads
###
### This step is required, and is the last step in this pipeline. Again you use only 10 threads and 50GB memory.
### You may inspect scipt_4_binning.sh to find we use 3 different software tools for binning, i.e.
### all contigs are binned in 3 different ways. You may of course comment out part of this if you like.
### The reason we use 3 tools here is that none of them is 'the best'. In script_5_MAGmaker.sh we use the
### dRep tool to dereplicate all bins, and if the same bin has been 'found' by two or more tools, they will
### be merged into one here.
###
# ./script_4_binning.sh $work_folder/assembly $work_folder/fastq $file_stem $work_folder/binning $threads




