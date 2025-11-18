#!/usr/bin/env python3

import argparse
import subprocess

# Argument parsing
parser = argparse.ArgumentParser(description="SVA-F annotation via BLAST")
parser.add_argument('--input_bed', required=True, help='Input BED file')
parser.add_argument('--svaf_types', required=True, help='FASTA file with SVA types')
parser.add_argument('--db_prefix', required=True, help='Prefix for the BLAST database')
parser.add_argument('--output_fasta', required=True, help='Temporary output FASTA file')
parser.add_argument('--output_blast', required=True, help='Output BLAST tabular result')
parser.add_argument('--output_bed', required=True, help='Final output BED file')

args = parser.parse_args()

# Step 1: Read BED and write FASTA
with open(args.input_bed) as inputBed, open(args.output_fasta, "w") as fasta:
    fastaLines = []
    for line in inputBed:
        line = line.rstrip().split("\t")
        name = line[3]
        seqId = line[6]
        sequence = line[17]
        fastaLines.append(f">{seqId}\n{sequence}\n")
    fasta.writelines(fastaLines)

# Step 2: Make BLAST DB and run BLAST
print(f"svaf db: {args.db_prefix}")
subprocess.run([
    "makeblastdb", "-in", args.svaf_types,
    "-out", args.db_prefix, "-dbtype", "nucl"
], check=True)

subprocess.run([
    "blastn", "-task", "blastn", "-evalue", "1e-20",
    "-db", args.db_prefix,
    "-query", args.output_fasta,
    "-outfmt", "6", "-out", args.output_blast
], check=True)

# Step 3: Parse BLAST results
blastResults = {}
with open(args.output_blast) as blast:
    for line in blast:
        line = line.strip().split("\t")
        seqId = line[0]
        if seqId not in blastResults:
            blastResults[seqId] = line[1]

# Step 4: Write updated BED
with open(args.input_bed) as inputBed, open(args.output_bed, "w") as outBed:
    lines = []
    for line in inputBed:
        line = line.rstrip().split("\t")
        name = line[3]
        seqId = line[6]
        if seqId in blastResults:
            line[3] = blastResults[seqId]
        lines.append("\t".join(line) + "\n")
    outBed.writelines(lines)
