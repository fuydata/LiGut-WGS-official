# this one will simply take paths to both files (R1 and R2) and run the pipeline individually.

# hey there
import argparse
import os
import subprocess
from pathlib import Path
from time import sleep
from datetime import datetime

parser = argparse.ArgumentParser(description="An example script.")

parser.add_argument("-r1", "--read-1", help="Reads all fasta/fastq/fastq.gz files from this directory", required=True)

parser.add_argument("-r2", "--read-2", help="Reads all fasta/fastq/fastq.gz files from this directory", required=True)

parser.add_argument("-b", "--batch-name", help="Batch name", required=True)

parser.add_argument("-r", "--ref-genome", help="Batch name", required=True)

parser.add_argument("-n", "--sample-name", help="Sample name", required=True)

parser.add_argument("-t", "--tmp-path", help="temporary path", required=True)

parser.add_argument("-q", "--qc-path", help="QC path", required=True)

parser.add_argument("-p", "--preprocessing-tool", default="trimgalore")

args = parser.parse_args()

# pathseq_ref_path = Path(str(Path.cwd()) + "/pathseq_refs")

# TEMPORARY FIX.
pathseq_ref_path = "/home/lhoffmann/DAS/LiGut-WGS/pathseq_refs"
print(pathseq_ref_path)

base_path = Path(Path.cwd(), args.batch_name)

inter_path = ""
if (args.preprocessing_tool == "trimgalore"):
    inter_path = Path(str(base_path) + "/trimgalore_outputs")
elif (args.preprocessing_tool == "fastp"):
    inter_path = Path(str(base_path) + "/fastp_outputs")

inter_path.mkdir(parents=True, exist_ok=True)

ubam_path = Path(str(base_path) + "/ubams")
ubam_path.mkdir(parents=True, exist_ok=True)

pathseq_counts_path = Path(str(base_path) + "/pathseq_outputs")
pathseq_counts_path.mkdir(parents=True, exist_ok=True)

############ STEP 1: run TrimGalore ############

TG_output_file_compression = None

file_1_name = Path(args.read_1).name.split(".")[0]
file_2_name = Path(args.read_2).name.split(".")[0]
ext_list = Path(args.read_1).suffixes
file_ext = "".join(ext_list)

if (TG_output_file_compression == None):
    if (".gz" in file_ext):
        TG_output_file_compression = ".fq.gz"
    else:
        TG_output_file_compression = ".fq"

tg_path1 = os.path.join(inter_path, file_1_name + "_val_1" + TG_output_file_compression)
tg_path2 = os.path.join(inter_path, file_2_name + "_val_2" + TG_output_file_compression)

print(tg_path1)
print(tg_path2)

pp_cmd = ""

if (args.preprocessing_tool == "trimgalore"):
    pp_cmd = f"trim_galore --cores 6 --output_dir {inter_path} --paired {args.read_1} {args.read_2}"
elif (args.preprocessing_tool == "fastp"):
    pp_cmd = f"/home/yfu/DAS/mcape/fastq_trim_decontaminate/fastp -w 16 -i {args.read_1} \
        -I {args.read_2} \
        -o {tg_path1} \
        -O {tg_path2}"

subprocess.run(pp_cmd, shell=True)

print("=====> UPDATE " + str(datetime.now()) + ": ✅ STEP 1 complete: ran " + args.preprocessing_tool)

############ END STEP 1 ############

############ STEP 2: run GATK FastqToSam ############

print("=====> UPDATE " + str(datetime.now()) + ": ➡️ Starting STEP 2: Run GATK fastqtosam")

output_ubam = f"{ubam_path}/{args.sample_name}.unmapped.bam"

fastqtosam_cmd = f"""
/home/yfu/DAS/mcape/gatk_analysis/gatk-4.6.1.0/gatk \
FastqToSam \
--FASTQ {tg_path1} \
--FASTQ2 {tg_path2} \
--TMP_DIR {args.tmp_path} \
--OUTPUT {output_ubam} \
--READ_GROUP_NAME {args.sample_name} \
--SAMPLE_NAME {args.sample_name} \
--LIBRARY_NAME {args.sample_name} \
--PLATFORM_UNIT illumina2000 \
--RUN_DATE 1970-01-01 \
--PLATFORM illumina \
--SEQUENCING_CENTER HawaiiTumorRegistry

"""

subprocess.run(fastqtosam_cmd, shell=True)
print("=====> UPDATE " + str(datetime.now()) + ": ✅ STEP 2 complete: ran FastqToSam")

############ END STEP 2 ############

############ STEP 3: run GATK PathSeq ############

print("=====> UPDATE " + str(datetime.now()) + ": ➡️ Starting STEP 3: Run PathSeq on reference genome")

pathseq_bac_cmd = f"""
/home/yfu/DAS/mcape/gatk_analysis/gatk-4.6.1.0/gatk PathSeqPipelineSpark \
    --spark-master local[8] \
    --java-options "-Xmx64g -XX:+UseParallelGC" \
    --input {output_ubam} \
    --tmp-dir {args.tmp_path} \
    --filter-bwa-image {pathseq_ref_path}/T2T_human_genomic.fa.img \
    --kmer-file {pathseq_ref_path}/T2T_human_kmers.hss \
    --microbe-dict {pathseq_ref_path}/bacterial/hg95_microbes_FINAL.dict \
    --microbe-bwa-image {pathseq_ref_path}/bacterial/hg95_microbes_FINAL.fa.img \
    --taxonomy-file {pathseq_ref_path}/bacterial/HumGut95_microbes_FINAL.db \
    --output {pathseq_counts_path}/{args.sample_name}_bacteria.pathseq.bam \
    --scores-output {pathseq_counts_path}/{args.sample_name}_bacteria.pathseq.txt \
    --score-metrics {pathseq_counts_path}/{args.sample_name}_bacteria.metrics.txt
    """

pathseq_viral_cmd = f"""
/home/yfu/DAS/mcape/gatk_analysis/gatk-4.6.1.0/gatk PathSeqPipelineSpark \
    --spark-master local[8] \
    --java-options "-Xmx64g -XX:+UseParallelGC" \
    --input {output_ubam} \
    --tmp-dir {args.tmp_path} \
    --filter-bwa-image {pathseq_ref_path}/T2T_human_genomic.fa.img \
    --kmer-file {pathseq_ref_path}/T2T_human_kmers.hss \
    --microbe-dict {pathseq_ref_path}/viral/viral_genomes_ALL.dict \
    --microbe-bwa-image {pathseq_ref_path}/viral/viral_genomes_ALL.fa.img \
    --taxonomy-file {pathseq_ref_path}/viral/NCBI_viruses_FINAL.db \
    --output {pathseq_counts_path}/{args.sample_name}_virus.pathseq.bam \
    --scores-output {pathseq_counts_path}/{args.sample_name}_virus.pathseq.txt \
    --score-metrics {pathseq_counts_path}/{args.sample_name}_virus.metrics.txt
    """

if (args.ref_genome == "bacteria"):
    print("RUNNING ON BACTERIAL REFERENCE GENOME")
    subprocess.run(pathseq_bac_cmd, shell=True)

elif (args.ref_genome == "virus"): 
    print("RUNNING ON VIRAL REFERENCE GENOME")
    subprocess.run(pathseq_viral_cmd, shell=True)

elif (args.ref_genome == "both"):
    print("RUNNING ON BOTH VIRAL AND BACTERIAL REFERENCE GENOME")
    subprocess.run(pathseq_bac_cmd, shell=True)
    subprocess.run(pathseq_viral_cmd, shell=True)

print("=====> UPDATE " + str(datetime.now()) + ": ✅ STEP 3 complete: ran GATK PathSeq on reference genome")    

print("=====> UPDATE " + str(datetime.now()) + ": ➡️ Starting STEP 4: Final multiQC check")

multiqc_command = f'''multiqc {inter_path} -o {args.qc_path}/multiqc_summary_after'''
subprocess.run(multiqc_command, shell=True)
print("Finished multiqc")

print("✅✅✅ Finished analyzing: " + args.sample_name)