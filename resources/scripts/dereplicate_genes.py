#!/usr/bin/env python

import sys
import pandas as pd
import pathlib
import shutil
import subprocess
from Bio import SeqIO
from Bio.SeqIO.FastaIO import SimpleFastaParser

# Output is redirected to a log file for debugging
if snakemake.log:
    sys.stderr = open(snakemake.log[0], "w")
    
# Threads, params, input and output files are read in
fnas = [pathlib.Path(f) for f in snakemake.input.get('fnas', '')]
faas = [pathlib.Path(f) for f in snakemake.input.get('faas', '')]
contig_sample = snakemake.params.get('contig_sample', '')
threads = snakemake.threads
prefix = pathlib.Path(snakemake.params.get('prefix', ''))
tempdir = pathlib.Path(snakemake.params.get('tempdir', ''))
basedir = pathlib.Path(snakemake.params.get('basedir', ''))
sim_method = snakemake.params.get('sim_method', '')
split_outdir = pathlib.Path(snakemake.output.get('split_fastadir', ''))
concat_fna = snakemake.output.get('concat_fna', '')
concat_faa = snakemake.output.get('concat_faa', '')
derep_fna = snakemake.output.get('derep_fna', '')
derep_faa = snakemake.output.get('derep_faa', '')

# Creates the necessary output directories
tempdir.mkdir(parents=True, exist_ok=True)
split_outdir.mkdir(parents=True, exist_ok=True)
split_outfiles = {contig_samp: split_outdir.joinpath(f'{contig_samp}.faa') for contig_samp in contig_sample}

# Fasta information (headers and sequences) are stored in a primary dict (cocat_seqs)
# The split_output dict holds indexes for the dereplicated sequences, which will be split to their respective files
concat_seqs = {}
split_output = {}

# Adds the contig_sample ID as a prefix to Prodigal fasta headers and concatenates them into a single file
# for nucleotide (.fna) and amino acid (.faa) files. This allows differentiation between identially named contigs,
# such as when 'Contig_1' is present in files from 2 separate samples
with open(concat_fna, 'w') as fna_out:
    for fna in fnas:
        fname = fna.stem.split('_predicted_genes')[0]
        split_output.update({fname: []})
        with open(fna, 'r') as fna_in:
            for header, seq in SimpleFastaParser(fna_in):
                ind = fname + '_' + header.split()[0]
                new_header = fname + '_' + header
                concat_seqs.update({ind: {'contsamp': fname, 'desc': new_header, 'Nuc_Seq': seq}})
                fna_out.write(f'>{new_header}\n{seq}\n')
with open(concat_faa, 'w') as faa_out:
    for faa in faas:
        fname = faa.stem.split('_predicted_genes')[0]
        with open(faa, 'r') as faa_in:
            for header, seq in SimpleFastaParser(faa_in):
                ind = fname + '_' + header.split()[0]
                concat_seqs[ind].update({'Amino_Seq': seq})
                new_header = concat_seqs[ind]['desc']
                faa_out.write(f'>{new_header}\n{seq}\n')

# Either derplicates genes from the amino acid file (AAI) or the nucleotide file (ANI), depending on user input
if sim_method == 'aai':
    concat_fasta = concat_faa
    derep_fasta = derep_faa
    concat_reffile = concat_fna
    derep_complement = derep_fna
    complement_seq = 'Nuc_Seq'
else:
    concat_fasta = concat_fna
    derep_fasta = derep_fna
    concat_reffile = concat_faa
    derep_complement = derep_faa
    complement_seq = 'Amino_Seq'
    
# Clusters genes with MMseqs via an executed shell command
shellcmd = f'mmseqs easy-cluster {concat_fasta} {prefix} {tempdir} \
        --min-seq-id 0.95 --cov-mode 1 -c 0.95 --cluster-mode 2 --threads {threads}'
subprocess.run(shellcmd, check=True, text=True, shell=True, stdout=sys.stderr, stderr=subprocess.STDOUT)

# Removes the created temporary directory and renames the dereplicated fasta to the proper suffix
shutil.rmtree(tempdir)
shutil.move(derep_fasta[:-4] + '.fasta', derep_fasta)

# The complementary dereplicated file is made (nucleotides if AAI was chosen or aminos if ANI was chosen)
# Also parses and stores the headers to split the dereplicated sequences back into individual files
# during the next step. One file will be created for each unique contig_sample ID
with open(derep_complement, 'w') as comp_out:
    with open(derep_fasta, 'r') as comp_in:
        for header, seq in SimpleFastaParser(comp_in):
            ind = header.split()[0]
            fname = concat_seqs[ind]['contsamp']
            split_output[fname].append(ind)
            comp_out.write(f'>{header}\n{concat_seqs[ind][complement_seq]}\n')

# The stored headers are used to query the master sequence dict and split outputs to their respective files
uniq_headers = set()
dup_list = []
# The file name (contig_sample ID) is removed from fasta headers again since they are being re-split.
for key in split_output.keys():
    with open(split_outfiles[key], 'w') as derep_out:
        for ind in split_output[key]:
            old_header = concat_seqs[ind]['desc']
            new_header = old_header[(len(key) + 1):]
            amino_seq = concat_seqs[ind]['Amino_Seq']
            # In the off chance that 2 contigs have the exact same header, DRAM will complain. So this chunk of
            # code double checks if a header already exists. If so, a small numeric suffix (;2) is added to
            # the end of the header line
            if new_header in uniq_headers:
                dup_num = dup_list.count(new_header) + 2
                dup_list.append(new_header)
                derep_out.write(f'>{new_header};{dup_num}\n{amino_seq}\n')
            else:
                derep_out.write(f'>{new_header}\n{amino_seq}\n')
            uniq_headers.add(new_header)
