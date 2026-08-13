import requests
import csv
import os
import time

# Function to query dbSNP for mutation type using rs number
def query_dbsnp(rs_number):
    url = f"https://api.ncbi.nlm.nih.gov/variation/v0/beta/refsnp/{rs_number}"
    try:
        response = requests.get(url)
        if response.status_code == 200:
            data = response.json()
            if data and "primary_snapshot_data" in data:
                alleles = data["primary_snapshot_data"]["allele_annotations"]
                for allele in alleles:
                    if "assembly_annotation" in allele:
                        consequences = allele["assembly_annotation"][0]["clinical"]["consequence"]
                        return consequences[0]["description"] if consequences else "Unknown"
        elif response.status_code == 404:
            print(f"rs_number {rs_number} not found.")
            return "Not Found"
        else:
            print(f"Received status code {response.status_code} for {rs_number}.")
            return "Error"
    except Exception as e:
        print(f"Error querying dbSNP for {rs_number}: {e}")
        return "Error"

# Function to query CADD score using the genomic position
def query_cadd(chromosome, position):
    url = f"https://cadd.gs.washington.edu/api/v1/scores/{chromosome}/{position}"
    try:
        response = requests.get(url)
        if response.status_code == 200:
            data = response.json()
            if 'score' in data:
                return data['score']
        else:
            print(f"Error retrieving CADD score for {chromosome}:{position}, status code: {response.status_code}")
            return "Error"
    except Exception as e:
        print(f"Error querying CADD for {chromosome}:{position}: {e}")
        return "Error"

# Function to process a filtered file, query mutation type and CADD score, and append them
def process_filtered_file(file_path):
    output_file_path = file_path.replace(".tsv", "_with_mutation_type_and_cadd.tsv")

    with open(file_path, 'r') as infile, open(output_file_path, 'w', newline='') as outfile:
        reader = csv.reader(infile, delimiter='\t')
        writer = csv.writer(outfile, delimiter='\t')
        
        # Read header and add "Mutation Type" and "CADD Score" columns
        header = next(reader)
        header.append("Mutation Type")
        header.append("CADD Score")
        writer.writerow(header)
        
        # Iterate over each row
        for row in reader:
            rs_number = row[3]  # Assuming the rs number is in the 4th column (index 3)
            chromosome = row[0]  # Assuming chromosome info is in the 1st column (index 0)
            position = row[1]    # Assuming position info is in the 2nd column (index 1)

            # Query dbSNP to get the mutation type
            mutation_type = query_dbsnp(rs_number)
            
            # Query CADD to get the CADD score
            cadd_score = query_cadd(chromosome, position)

            # Append the mutation type and CADD score to the row and write it to the new file
            row.append(mutation_type)
            row.append(cadd_score)
            writer.writerow(row)
            
            time.sleep(1)  # Sleep for 1 second between queries

        print(f"Processed {file_path}, output written to {output_file_path}")

# Main function to iterate over all filtered files in the directory
def process_all_filtered_files(directory):
    for filename in os.listdir(directory):
        if filename.endswith("_filtered_output.tsv"):
            file_path = os.path.join(directory, filename)
            process_filtered_file(file_path)

# Specify the directory containing the filtered files
filtered_files_directory = "./filtered_files"  # Change this to your directory path
process_all_filtered_files(filtered_files_directory)

