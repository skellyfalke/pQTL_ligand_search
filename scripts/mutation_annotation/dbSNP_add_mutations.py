import requests
import csv
import os

# Function to query dbSNP for mutation type using rs number
def query_dbsnp(rs_number):
    url = f"https://api.ncbi.nlm.nih.gov/variation/v0/beta/refsnp/{rs_number}"

    try:
        response = requests.get(url)
        if response.status_code == 200:
            data = response.json()
            # Check if the response contains the desired data for mutation type
            if data and "primary_snapshot_data" in data:
                # Extract the allele info which contains consequence data
                alleles = data["primary_snapshot_data"]["allele_annotations"]
                for allele in alleles:
                    if "assembly_annotation" in allele:
                        consequences = allele["assembly_annotation"][0]["clinical"]["consequence"]
                        # Return the first consequence for simplicity
                        return consequences[0]["description"] if consequences else "Unknown"
        return "Unknown"
    except Exception as e:
        print(f"Error querying dbSNP for {rs_number}: {e}")
        return "Error"

# Function to process a filtered file, query mutation type, and append it
def process_filtered_file(file_path):
    output_file_path = file_path.replace(".tsv", "_with_mutation_type.tsv")

    with open(file_path, 'r') as infile, open(output_file_path, 'w', newline='') as outfile:
        reader = csv.reader(infile, delimiter='\t')
        writer = csv.writer(outfile, delimiter='\t')
        
        # Read header and add "Mutation Type" column
        header = next(reader)
        header.append("Mutation Type")
        writer.writerow(header)
        
        # Iterate over each row
        for row in reader:
            rs_number = row[3]  # Assuming the rs number is in the 4th column (index 3)
            
            # Query dbSNP to get the mutation type
            mutation_type = query_dbsnp(rs_number)
            
            # Append the mutation type to the row and write it to the new file
            row.append(mutation_type)
            writer.writerow(row)
        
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
