import requests
import csv
import os

# Function to query gnomAD for mutation type using rs number
def query_gnomad(rs_number):
    url = f"https://gnomad.broadinstitute.org/api/"
    
    # GraphQL query to search by rsID
    query = """
    {
      variant(variantId: "%s") {
        variantId
        consequence
      }
    }
    """ % rs_number

    try:
        response = requests.post(url, json={'query': query})
        if response.status_code == 200:
            data = response.json()
            if data and "data" in data and "variant" in data["data"]:
                return data["data"]["variant"]["consequence"]
        return "Unknown"
    except Exception as e:
        print(f"Error querying gnomAD for {rs_number}: {e}")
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
            
            # Query gnomAD to get the mutation type
            mutation_type = query_gnomad(rs_number)
            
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
