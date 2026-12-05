# LiGut-WGS-official

## 1. How to use
### 3.1. step1_run_multithread.py

**Summary:** Assigns microbial abundance scores to every pair of forward/reverse fastq files in a directory.

**Input data:** a directory containing forward/reverse fastq files for each sample.

**Required arguments:**

`-i` (or `--input-dir`): the directory containing all fastq input files. Accepts *.fastq, *fq, *.fastq.gz, and *fq.gz.
`-b` (or `--batch-name`):  titles your workflow to make it easy to keep track.

NOTE: each sample must have forward and reverse sequences and named as follows (where xxxxx is the sample name):

○	xxxxx_N_1.fq (normal, forward sequence)
○	xxxxx_N_2.fq (normal, reverse sequence); OR

○	xxxxx_T_1.fq (tumor, forward sequence)
○	xxxxx_T_2.fq (tumor, reverse sequence)

**Optional arguments:**

`-r` (or `--reference-genome`): The type of reads to detect - either `bacteria`, `virus`, or `both`. (default `bacteria`)
`-t` (or `--threads`): Number of samples to run simultaneously (default 1)

**Output data:** a directory containing PathSeq microbial abundance scores for every sample, aligned to gut microbiota. This directory would be `<your current directory>/<batch name>/pathseq_outputs/*`

**Simple example:** `nohup python step1_run_multithread.py -i /home/user1/fastq_location -b batch1 -b 3 > output.txt`

where `/home/user1/fastq_location` is the folder where all files are located, and `batch1` is the batch name. We run three samples at once. It is highly recommended to use nohup.
