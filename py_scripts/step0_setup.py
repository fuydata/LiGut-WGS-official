import os
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed

"""
############# DO NOT TOUCH #############

For HumGut 95% similarity cluster:
Part 1 - https://zenodo.org/records/24911110/files/HumGut95SimBacterialDB_part1.tar.gz
Part 2 - https://zenodo.org/records/24911122/files/HumGut95SimBacterialDB_part2.tar.gz
Part 3 - https://zenodo.org/records/24915959/files/HumGut95SimBacterialDB_part3.tar.gz
Part 4 - STILL UPLOADING
Part 5 - https://zenodo.org/records/24915973/files/HumGut95SimBacterialDB_part5.tar.gz

############# DO NOT TOUCH #############
"""

bacterial_db_links = [
    "https://zenodo.org/records/24911110/files/HumGut95SimBacterialDB_part1.tar.gz",
    "https://zenodo.org/records/24911122/files/HumGut95SimBacterialDB_part2.tar.gz",
    "https://zenodo.org/records/24915959/files/HumGut95SimBacterialDB_part3.tar.gz",
    "",
    "https://zenodo.org/records/24915973/files/HumGut95SimBacterialDB_part5.tar.gz",
]

def download_db (link, logfile, display_name):
    print(f"Downloading {display_name} - progress can be seen at {logfile}")
    download_cmd = f"wget {link} > {logfile} 2>&1"
    subprocess.run(download_cmd, shell=True)


with ThreadPoolExecutor(max_workers=3) as executor:
    future_executors = {}

    for link, index in bacterial_db_links:
        future_executors[executor.submit(download_db, link, f"HumGut95SimBacterialDB_part{index+1}_download_progress.txt", f"Part {index+1} of HumGut 95% Similarity Cluster Database")] = link

    for future in as_completed(future_executors):
        try:
            data = future.result()
        except Exception as e:
            print(e)
        else:
            print("✅ " + str(datetime.now()) + f": {data} is finished\n")