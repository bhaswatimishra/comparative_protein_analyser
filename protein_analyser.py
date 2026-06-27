import requests
from Bio import SeqIO
import pandas as pd
from Bio.SeqUtils.ProtParam import ProteinAnalysis
gene = input("Enter the protein name :").upper()
def getting_id() :
   organism = input("Enter the organism : ").split()
   clear_name= " ".join(organism)
   try :
       url = (f'https://rest.uniprot.org/uniprotkb/search?'
       f'query=gene_exact:{gene}+AND+organism_name:"{clear_name}"+AND+reviewed:true'
       f'&includeIsoform=false'
       f'&format=json'
       )
       protein_info = requests.get(url)
       data = protein_info.json()
       protein_id = data["results"][0]["primaryAccession"]
       try :
           fasta_url = f"https://rest.uniprot.org/uniprotkb/{protein_id}.fasta"
           response = requests.get(fasta_url).text
           with open("sample_protein.fasta","a") as f :
               f.write(response)
       except Exception as E :
           print("Invalid ID")
   except Exception as E :
       print(E)

print("Your 1st species entered will be the standard species to compare with")
getting_id()
while True :
    more = input("More species to add :").upper()
    if more == "YES" :
       getting_id()
    else :
        break
record = SeqIO.parse("sample_protein.fasta","fasta")
record_list = list(record)
seq_box={}
reference_seq = record_list[0].seq
for i in range(len(record_list)) :
    sequence = record_list[i].seq
    if sequence != reference_seq :
       seq_box[record_list[i].id] = {}
       seq_box[record_list[i].id]["sequence"]=sequence

for header in seq_box :
    difference_aa = []
    difference_box = []
    analyse_seq = ProteinAnalysis(seq_box[header]["sequence"])
    for i, (a1,a2) in enumerate(zip(reference_seq,seq_box[header]["sequence"]),start= 1) :
        if a1 != a2 :
            difference_box.append(i)
            difference_aa.append([a1,a2])
    seq_box[header]["difference_positions"] = difference_box
    seq_box[header]["position if AA"] = difference_aa
    seq_box[header]["total diff"] = len(difference_box)
    seq_box[header]["total length"] = len(seq_box[header]["sequence"])
    seq_box[header]["similiarity"] = 100 -((len(difference_box)/len(seq_box[header]["sequence"]))*100)
    seq_box[header]["mol weight"] = analyse_seq.molecular_weight()
df = pd.DataFrame(seq_box)
df.to_csv("protein_data.csv",index = False)
