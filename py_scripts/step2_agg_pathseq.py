import argparse
import os
import pandas as pd
import sys

parser = argparse.ArgumentParser(description="An example script.")

parser.add_argument("-i", "--input-dir", help="Input directory", required=True)
parser.add_argument("-t", "--taxonomy-level", default="species", help="")
parser.add_argument("-c", "--counts", default="raw", help="")
parser.add_argument("-p", "--paired", action="store_true")
parser.add_argument("-x", "--cutoff-count", default=0, help="")
parser.add_argument("-v", "--cutoff-prevalence", default=0, help="")

args = parser.parse_args()

valid_taxonomies = ["phylum", "class", "order", "family", "genus", "species"]

if (args.counts != "raw" and args.counts != "relative"):
    print(f"{args.counts} is not a valid value. Please use 'raw' or 'relative' instead.")
    sys.exit()
elif (not args.taxonomy_level in valid_taxonomies):
    print(f"{args.taxonomy_level} is not a valid value. Please use one of {str(valid_taxonomies)} instead.")
    sys.exit()

print(f'Consolidating all samples in {args.input_dir}:' )
print(f'Paired: {args.paired}')
print(f'Taxonomy level: {args.taxonomy_level}')
print(f'Aggregating by {args.counts} counts...')
if (float(args.cutoff_count) > 0 or float(args.cutoff_prevalence) > 0):
    print(f'Keeping taxa with >={str(args.cutoff_count)} unambiguous reads in at least {str(args.cutoff_prevalence)}% of samples')

def consolidate(directory, by="unambiguous", taxon_level="species"):
    NH_df = pd.DataFrame()
    paired_samples = []

    for file in os.listdir(directory):
        if (".pathseq.txt" in file):
            #print(file)
            patientID = file.split(".")[0]
            df = pd.read_csv(os.path.join(directory, file), delimiter="\t")
            NH_species = df.loc[df["type"] == taxon_level]
            value = NH_species[[by]]
            s = value.rename(columns={by: patientID})
            s.index = list(NH_species["name"])
            #s["taxonomy_ID"] = list(NH_species["tax_id"])

            if (NH_df.shape[0] == 0):
                NH_df = s
            else:
                NH_df = pd.concat([NH_df, s], axis=1)

                if (args.paired):
                    rawSampleID = patientID[:-2]
                    designation = patientID[-2:]

                    if (designation == "_N" and rawSampleID + "_T" in list(NH_df.columns)):
                        paired_samples.append(rawSampleID + "_N")
                        paired_samples.append(rawSampleID + "_T")
                    elif (designation == "_T" and rawSampleID + "_N" in list(NH_df.columns)):
                        paired_samples.append(rawSampleID + "_N")
                        paired_samples.append(rawSampleID + "_T")

    if (args.paired):
        NH_df = NH_df[paired_samples]      

    print (f'{NH_df.shape[1]} columns aggregated.')
    return NH_df

final_df = None

# the most raw, unfiltered dataframe sorted by unambiguous reads. Used to determine which taxa are rare/low count.
reference_unambiguous_unfiltered_df = consolidate(args.input_dir, "unambiguous", args.taxonomy_level)

if (args.counts == "raw"):
    final_df = consolidate(args.input_dir, "score", args.taxonomy_level)
elif (args.counts == "relative"):
    final_df = consolidate(args.input_dir, "score_normalized", args.taxonomy_level)

mask = reference_unambiguous_unfiltered_df >= float(args.cutoff_count)
prevalence_cutoff = float(args.cutoff_prevalence) / 100

# filter taxa (if set by the user)
print(str(reference_unambiguous_unfiltered_df.shape[0]) + " taxa before filtering")
present_values = mask.sum(axis=1)
absent_values = present_values.apply(lambda x: reference_unambiguous_unfiltered_df.shape[1] - x)
NH_prevalence = pd.DataFrame({"present": present_values, "absent": absent_values})
NH_prevalence["isPrevalent"] = NH_prevalence["present"].apply(lambda x: (x / reference_unambiguous_unfiltered_df.shape[1]) >= prevalence_cutoff)

filtered_taxa = NH_prevalence.loc[NH_prevalence["isPrevalent"] == True]
final_df = final_df.loc[list(filtered_taxa.index)]

print(str(final_df.shape[0]) + " taxa after filtering")


if (not final_df.empty):
    final_df.fillna(0, inplace=True)
    final_csv_name = ""
    if (args.paired):
        final_csv_name = f"out_{args.taxonomy_level}_{args.counts}_FINAL_PAIRED.csv"
    else:
        final_csv_name = f"out_{args.taxonomy_level}_{args.counts}_FINAL.csv"
    final_df.to_csv(final_csv_name)
    print("✅ Consolidated to CSV: " + final_csv_name)

