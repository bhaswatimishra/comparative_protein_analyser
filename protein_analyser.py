import requests                    # Used to communicate with the UniProt REST API
from Bio import SeqIO              # Used for reading FASTA files
import pandas as pd                # Used for creating tables (DataFrames)
from Bio.SeqUtils.ProtParam import ProteinAnalysis
# ProteinAnalysis calculates molecular weight, pI, amino acid composition, etc.

# Take gene/protein name from user
gene = input("Enter the protein name :").upper()

# .upper() converts the input into uppercase
# Example:
# tp53 -> TP53


def getting_id() :

   # Take organism name from user
   organism = input("Enter the organism : ").split()

   # .split() converts sentence into list
   # Example:
   # "Homo sapiens"
   # ->
   # ["Homo","sapiens"]

   clear_name= " ".join(organism)

   # Join the list back into a proper string
   # ["Homo","sapiens"]
   # ->
   # "Homo sapiens"

   try :

       # UniProt REST API URL
       url = (f'https://rest.uniprot.org/uniprotkb/search?'
       f'query=gene_exact:{gene}+AND+organism_name:"{clear_name}"+AND+reviewed:true'
       f'&includeIsoform=false'
       f'&format=json'
       )

       # Send GET request
       protein_info = requests.get(url)

       # Convert JSON response into Python dictionary
       data = protein_info.json()

       # Access first search result
       protein_id = data["results"][0]["primaryAccession"]

       try :

           # URL to download FASTA sequence
           fasta_url = f"https://rest.uniprot.org/uniprotkb/{protein_id}.fasta"

           # Download FASTA as text
           response = requests.get(fasta_url).text

           # "a" = append mode
           # Existing file is not overwritten
           with open("sample_protein.fasta","a") as f :

               f.write(response)

       except Exception as E :

           print("Invalid ID")

   except Exception as E :

       print(E)


print("Your 1st species entered will be the standard species to compare with")

# Download first protein sequence
getting_id()


while True :

    # Ask user whether they want to add another species
    more = input("More species to add :").upper()

    if more == "YES" :

       getting_id()

    else :

        # Exit infinite loop
        break


# Read FASTA file
record = SeqIO.parse("sample_protein.fasta","fasta")

# SeqIO.parse() returns a generator
# Convert generator into list for easy indexing

record_list = list(record)

# Empty dictionary to store comparison results
seq_box={}

# First sequence is taken as reference
reference_seq = record_list[0].seq


# Loop through every sequence
for i in range(len(record_list)) :

    sequence = record_list[i].seq

    # Skip reference sequence itself
    if sequence != reference_seq :

       # Create nested dictionary
       seq_box[record_list[i].id] = {}

       # Store sequence
       seq_box[record_list[i].id]["sequence"]=sequence


# Loop through every non-reference protein
for header in seq_box :

    # Empty lists for storing mutation details
    difference_aa = []
    difference_box = []

    # Create ProteinAnalysis object
    analyse_seq = ProteinAnalysis(seq_box[header]["sequence"])

    # zip(reference, sequence)
    # pairs amino acids position by position
    #
    # Example:
    # ABCD
    # ABFD
    #
    # zip()
    # A A
    # B B
    # C F
    # D D

    # enumerate() adds position number
    # start=1 means indexing starts from 1 instead of 0

    for i, (a1,a2) in enumerate(zip(reference_seq,seq_box[header]["sequence"]),start= 1) :

        # Compare amino acids
        if a1 != a2 :

            # Store mutation position
            difference_box.append(i)

            # Store original and mutated amino acid
            # Example:
            # ["R","H"]
            difference_aa.append([a1,a2])

    # Save mutation positions
    seq_box[header]["difference_positions"] = difference_box

    # Save amino acid substitutions
    seq_box[header]["position if AA"] = difference_aa

    # Total number of mutations
    seq_box[header]["total diff"] = len(difference_box)

    # Protein length
    seq_box[header]["total length"] = len(seq_box[header]["sequence"])

    # Percentage similarity
    # Formula:
    # 100 - (% different residues)

    seq_box[header]["similiarity"] = 100 -((len(difference_box)/len(seq_box[header]["sequence"]))*100)

    # Calculate molecular weight
    seq_box[header]["mol weight"] = analyse_seq.molecular_weight()


# Convert nested dictionary into DataFrame
df = pd.DataFrame(seq_box)

# Save results into CSV file
df.to_csv("protein_data.csv",index = False)

# index=False prevents pandas from writing row numbers
