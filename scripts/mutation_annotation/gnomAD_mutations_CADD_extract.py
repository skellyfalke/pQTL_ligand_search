import requests
import csv
import os
import time
import json

# Function to query gnomAD using GraphQL
def query_gnomad(chromosome, position, ref, alt, retry_count=0):
    # Remove 'chr' prefix if present
    if chromosome.startswith("chr"):
        chromosome = chromosome[3:]
    
    # Construct the variant ID in the form "chromosome-position-ref-alt"
    variant_id = f"{chromosome}-{position}-{ref}-{alt}"
    
    # gnomAD API endpoint
    url = "https://gnomad.broadinstitute.org/api"
    
    # GraphQL query to retrieve the variant data
    query = {
        "query": f"""
        {{
            variant(variantId: "{variant_id}") {{
                variantId
                cadd
                variantType
            }}
        }}
        """
    }

    headers = {
        'Content-Type': 'application/json',
    }
    
    print(f"Querying gnomAD with variant ID: {variant_id}")

    try:
        response = requests.post(url, headers=headers, json=query)
        
        if response.status_code == 200:
            data = response.json()
            if 'data' in data and 'variant' in data['data']:
                variant_data = data['data']['variant']
                mutation_type = variant_data.get('variantType', 'Unknown')
                cadd_score = variant_data.get('cadd', 'Unknown')
                return mutation_type, cadd_score, None
            else:
                print(f"Variant {variant_id} not found in gnomAD.")
                return "Not Found", "Not Found", None
        elif response.status_code == 429:  # Rate limited
            if retry_count < 5:  # Retry up to 5 times
                print("Rate limited. Retrying after delay...")
                time.sleep(5 * (retry_count + 1))  # Exponential backoff
                return query_gnomad(chromosome, position, ref, alt, retry_count + 1)
            else:
                print(f"Max retries reached for {variant_id}")
                return "Rate Limited", "Rate Limited", None
        else:
            print(f"Received status code {response.status_code} for {variant_id}.")
            return "Error", "Error", None
    except Exception as e:
        print(f"Error querying gnomAD for {variant_id}: {e}")
        return "Error", "Error", None

# Function to process a single filtered TSV file
def process_filtered_file(file_path):
    output_file_path = file_path.replace(".tsv", "_with_mutation_type_and_cadd.tsv")
    print(f"Processing {file_path}")
    
    try:
        with open(file_path, 'r') as infile, open(output_file_path, 'w', newline='') as outfile:
            reader = csv.reader(infile, delimiter='\t')
            writer = csv.writer(outfile, delimiter='\t')

            # Read and write the header
            header = next(reader)
            header.extend(["Mutation Type", "CADD Score"])
            writer.writerow(header)

            # Process each row in the input file
            for row in reader:
                chromosome, position, ref, alt = row[0], row[1], row[5], row[4]
                mutation_type, cadd_score, _ = query_gnomad(chromosome, position, ref, alt)
                row.extend([mutation_type, cadd_score])
                writer.writerow(row)

                # Delay between queries to avoid being rate limited
                time.sleep(1)
            
    except Exception as e:
        print(f"Failed to process file {file_path}: {e}")

# Function to process all filtered TSV files in a directory
def process_all_filtered_files(directory):
    for filename in os.listdir(directory):
        if filename.endswith("_filtered_output.tsv"):
            file_path = os.path.join(directory, filename)
            process_filtered_file(file_path)

# Directory containing the filtered files
filtered_files_directory = "./filtered_files"
process_all_filtered_files(filtered_files_directory)

