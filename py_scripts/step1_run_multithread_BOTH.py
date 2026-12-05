import argparse
import os
import subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime

# this runs the sample, but ignores whether it has tumor or normal or not.

parser = argparse.ArgumentParser(description="An example script.")

parser.add_argument("-i", "--input-dir", help="Reads all fasta/fastq/fastq.gz files from this directory", required=True)

parser.add_argument("-b", "--batch-name", help="Batch name", required=True)

parser.add_argument("-r", "--ref-genome", help="Batch name", default="bacteria")

parser.add_argument("-q", "--quality-score", type=int, default=20, help="reads with phred value below this will be filtered out.")

parser.add_argument("-t", "--threads", type=int, default=1, help="reads with phred value below this will be filtered out.")

parser.add_argument("-c", "--cores", type=int, default=8, help="reads with phred value below this will be filtered out.")

parser.add_argument("-p", "--preprocessing-tool", help = "preprocessing tool", default="trimgalore")

parser.add_argument("-s", "--skip-init", type=bool, default=False, help="set this to True if the directory and TrimGalore files are already created, and you just need to run the Cromwell pipeline.")

args = parser.parse_args()

# print(args.input_dir)

base_path = Path(Path.cwd(), args.batch_name)

if (not args.skip_init):
    base_path.mkdir(parents=True, exist_ok=True)

log_path = Path(Path.cwd(), args.batch_name + "/logs")

if (not args.skip_init):
    log_path.mkdir(parents=True, exist_ok=True)

inter_path = Path(Path.cwd(), args.batch_name, args.preprocessing_tool+"_outputs")

if (not args.skip_init):
    inter_path.mkdir(parents=True, exist_ok=True)

tmp_path = Path(Path.cwd(), args.batch_name + "/GATK_tmp")

if (not args.skip_init):
    tmp_path.mkdir(parents=True, exist_ok=True)

qc_before = Path(Path.cwd(), args.batch_name + "/qc_summary")

if (not args.skip_init):
    qc_before.mkdir(parents=True, exist_ok=True)

TG_output_file_compression = None

def verify_file(file, dir):
    global TG_output_file_compression
    acceptable_ext = [".fastq.gz", ".fq.gz", ".fastq", ".fq"]
    ext_list = Path(file).suffixes
    ext_joined = "".join(ext_list)
    file_name = file.split(".", 1)[0]

    if (not (ext_joined in acceptable_ext)):
        return False
    
    if (TG_output_file_compression == None):
        if (".gz" in ext_joined):
            TG_output_file_compression = ".fq.gz"
        else:
            TG_output_file_compression = ".fq"
    
    # if xxxxx_N_1.fastq exists, verify if:
    # 1) xxxxx_N_2.fastq,
    # 2) xxxxx_T_1.fastq,
    # 3) xxxxx_T_2.fastq exists.

    if (file_name[-2:] == "_1"):
        file_variations = [file_name[:-2] + "_1",
                           file_name[:-2] + "_2"]
        
        all_exist = True
        for file_variation in file_variations:
            if not Path(dir, file_variation + ext_joined).is_file():
                print("❌ " + file + " exists, but its counterpart " + file_variation + ext_joined + " does not exist. Ignoring.")
                all_exist = False
        
        if (not all_exist):
            return False

        print("✅ All files exist for: " + file_name[:-2])

        return ({
            "sample_name": file_name[:-4],
            "sample_name_with_designation": file_name[:-2],
            "r_1": os.path.join(dir, file_variations[0] + ext_joined),
            "r_2": os.path.join(dir, file_variations[1] + ext_joined),
            "res_1": os.path.join(inter_path, file_variations[0] + "_val_1" + TG_output_file_compression),
            "res_2": os.path.join(inter_path, file_variations[1] + "_val_2" + TG_output_file_compression),
        }) 
        
    
    elif (file_name[-4:] == "_N_2" or file_name[-4:] != "_T_1" or file_name[-4:] != "_T_2"):
        return True
    
    else:
        print("❌ " + file_name + " does not end in *_N_1, *_N_2, *_T_1, or *_T_2. Ignoring.")
        return False # not in proper format

input_dir = args.input_dir
base_dir = str(Path.cwd())

############ STEP 1: run TrimGalore ############

print ("===== Checking all files in input directory: " + input_dir + " =====\n")
to_runTG = []
for files in os.listdir(input_dir):
    res = verify_file(files, input_dir)
    if (not isinstance(res, bool)):
        to_runTG.append(res)

for item in to_runTG:
    print(item)

fastqc_command = f"fastqc -o {qc_before} -t 20 {input_dir}/*"
print("Step 0a: Running fastqc: " + fastqc_command)
subprocess.run(fastqc_command, shell=True)
print("Finished fastqc")

multiqc_command = f"multiqc {qc_before} -o {qc_before}/multiqc_summary_before"
print("Step 0b: Running multiqc: " + multiqc_command)
subprocess.run(multiqc_command, shell=True)
print("Finished multiqc")

print("Running with " + str(args.threads) + " threads")

def run_workflow(entry):
    workflow_cmd = f"""python /home/lhoffmann/DAS/LiGut-WGS/scripts/step1_run_individual_BOTH.py \
    -r1 {entry['r_1']} \
    -r2 {entry['r_2']} \
    -b {args.batch_name} \
    -t {tmp_path} \
    -q {qc_before} \
    -r {args.ref_genome} \
    -p {args.preprocessing_tool} \
    -n {entry['sample_name_with_designation']} > {log_path}/{entry['sample_name_with_designation']}_progress.txt 2>&1 
    """

    print("➡️ " + str(datetime.now()) + f": Starting to run on: {entry['sample_name_with_designation']}\n")
    print(f"Progress can be seen at: {log_path}/{entry['sample_name_with_designation']}_progress.txt")

    subprocess.run(workflow_cmd, shell=True)
    return entry['sample_name_with_designation']

with ThreadPoolExecutor(max_workers=args.threads) as executor:
    future_executors = {executor.submit(run_workflow, ent): ent for ent in to_runTG}

    for future in as_completed(future_executors):
        try:
            data = future.result()
        except Exception as e:
            print(e)
        else:
            print("✅ " + str(datetime.now()) + f": {data} is finished\n")