# Protein Analyzer

## Overview

Protein Analyzer is a Python-based bioinformatics project that retrieves protein sequences from the UniProt database and performs basic physicochemical analysis using Biopython.

The project demonstrates how biological databases and Python libraries can be combined to automate common protein analysis tasks.

---

## Features

- Retrieve protein sequences from UniProt
- Calculate molecular weight
- Calculate theoretical isoelectric point (pI)
- Calculate instability index
- Calculate aromaticity
- Calculate GRAVY (Grand Average of Hydropathy)
- Display amino acid composition
- Generate a simple protein analysis report

---

## Technologies Used

- Python
- Biopython
- Requests
- UniProt REST API

---

## Workflow

1. Enter a protein or gene name.
2. Retrieve the corresponding protein sequence from UniProt.
3. Analyze the sequence using Biopython's ProtParam module.
4. Display the calculated physicochemical properties.


## Limitations

- Requires an active internet connection.
- Uses reviewed UniProt entries only.
- Analysis is based on the primary amino acid sequence.
- Does not perform structural prediction or functional annotation.

---


## Purpose

This project was developed as part of my bioinformatics learning journey to gain experience with biological REST APIs, sequence retrieval, and protein analysis using Python.
