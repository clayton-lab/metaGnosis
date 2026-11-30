#!/usr/bin/env python

import sys
import pandas as pd
import pathlib
from Bio import SeqIO
from mag_annotator import annotate_bins  # DRAM's underlying python tools are imported
from mag_annotator.utils import setup_logger
import shutil

if snakemake.log:
    sys.stderr = open(snakemake.log[0], "w")

# Wildcards, params, input and output files are read in
contig_sample = snakemake.params.get('contig_sample', '')
orf_clustfile = snakemake.input.get('gene_clust', '')
derep_genes = snakemake.input[0]
annot_file = snakemake.input.get('annotations', '')[0]
concat_fna = snakemake.input.get('concat_fasta', '')
contigs = snakemake.input.get('contigs', '')
prodigal_faas = snakemake.input.get('faas', '')
prodigal_fnas = snakemake.input.get('fnas', '')
prodigal_gffs = snakemake.input.get('gffs', '')
annot_contigs = snakemake.output.get('annot_contigs', '')
contig_faa = snakemake.output.get('contig_faa', '')
contig_fna = snakemake.output.get('contig_fna', '')
contig_gff = snakemake.output.get('contig_gff', '')
output_annot = snakemake.output.get('annotations', '')
contig_samples = snakemake.params.get('contig_samples', '')
outdir = pathlib.Path(snakemake.params.get('outdir', ''))
temp_outdir = pathlib.Path(snakemake.params.get('tempdir', ''))

outdir.mkdir(parents=True, exist_ok=True)
temp_outdir.mkdir(parents=True, exist_ok=True)

log_file_path = temp_outdir.joinpath("annotate.log")
logger = annotate_bins.logging.getLogger("annotation_log")
annotate_bins.setup_logger(logger, log_file_path)

samp_ins = {}
for contig_samp in contig_samples:
    samplist = [f for flist in [contigs, prodigal_faas, prodigal_fnas, prodigal_gffs] for f in flist if contig_samp in f]
    samp_ins.update({contig_samp: {'contigs': samplist[0], 'faa': samplist[1], 'fna': samplist[2], 'gff': samplist[3]}})

print('Reading annotations', file=sys.stderr)

# The annotations outputted by DRAM are parsed
annotations = pd.read_csv(annot_file, sep='\t', engine='c', index_col=0, dtype='object')

# Broken KO numbers (those which have more than one KO, separated by a comma) are fixed
comma_ko = annotations.loc[annotations['ko_id'].str.contains(',', na=False)].index
annotations.loc[comma_ko, 'ko_id'] = annotations.loc[comma_ko, 'kegg_hit'].str.extract('ko:(K\d{5})', expand=True)[0]

# The actual contig sample ID is found for each ORF. Splitting by _ isn't used in case the user wants to use underscores in their naming scheme
# Cluster representatives are in the left column, members in the right
orf_clust = pd.read_csv(orf_clustfile, header=None, engine='c', sep='\t', names=['ORF_ClustID', 'ORF_ID'], dtype='object').set_index('ORF_ID')

orf_source = {}
for orf in orf_clust.index:
    for contig_samp in contig_samples:
        if contig_samp in orf:
            orf_source.update({orf: contig_samp})
            break
orf_source_df = pd.DataFrame.from_dict(orf_source, orient='index', columns=['Contig_Sample']).rename_axis('ORF_ID')
orf_clust = pd.concat([orf_clust, orf_source_df], axis=1, sort=False).reset_index()

# The clustered ORFs (which were dereplicated by ANI similarity) are given the same annotations as their representative ORF
clust_agg = orf_clust.groupby('ORF_ClustID', as_index=True, sort=False).agg(tuple)
annotated_clust = clust_agg.join(annotations).explode(['ORF_ID', 'Contig_Sample']).reset_index().set_index('ORF_ID')\
        .drop(columns='fasta').rename(columns={'Contig_Sample': 'fasta'})

# Columns are reordered so the non-DRAM columns are moved to the end
annotated_clust = annotated_clust[annotated_clust.columns[annotated_clust.columns != 'ORF_ClustID'].to_list() + ['ORF_ClustID']]

print('Creating annotations for all genes', file=sys.stderr)
# Contig information including the start and end positions of each ORF are extracted from the full gene fna file
# (i.e., the concatenated file that was used to dereplicate genes)
full_annotations = pd.concat([annotate_bins.get_gene_data(concat_fna), annotated_clust], axis=1, sort=False)

full_annotations['scaffold'].replace({f'{prefix}_': '' for prefix in full_annotations['fasta'].unique()}, regex=True, inplace=True)
full_annotations['file_header'] = full_annotations['scaffold'] + '_' + full_annotations['gene_position'].astype(str)
annotations_list = []
for contig_samp in contig_samples:
    samp_outdir = temp_outdir.joinpath(contig_samp)
    samp_outdir.mkdir(parents=True, exist_ok=True)
    annot = full_annotations[full_annotations['fasta'] == contig_samp].reset_index(names='Full_ID').set_index('file_header')
    renamed_scaffolds = samp_outdir.joinpath(f'contigs.renamed.fa').as_posix()
    annotated_faa = samp_outdir.joinpath(f'genes.annotated.faa').as_posix()
    annotated_fna = samp_outdir.joinpath(f'genes.annotated.fna').as_posix()
    renamed_gffs = samp_outdir.joinpath(f'genes.annotated.gff').as_posix()
    current_gbk = outdir.joinpath(f'{contig_samp}.gbk') # This never actually gets made because it takes waaaay too long. Shhh....
    
    print(f'Annotating input files for {contig_samp}', file=sys.stderr)
    annotate_bins.rename_fasta(samp_ins[contig_samp]['contigs'], renamed_scaffolds, prefix=contig_samp)
    annotate_bins.create_annotated_fasta(samp_ins[contig_samp]['faa'], annot, annotated_faa, name=contig_samp)
    annotate_bins.create_annotated_fasta(samp_ins[contig_samp]['fna'], annot, annotated_fna, name=contig_samp)
    annotate_bins.annotate_gff(samp_ins[contig_samp]['gff'], renamed_gffs, annot, prefix=contig_samp)

    annotations_list.append(
        annotate_bins.Annotation(
            name=contig_samp,
            scaffolds=renamed_scaffolds,
            genes_faa=annotated_faa,
            genes_fna=annotated_fna,
            gff=renamed_gffs,
            gbk=current_gbk,
            annotations=annot,
            trnas=None,
            rrnas=None,
        )
    )

print('Annotation complete. Merging annotations', file=sys.stderr)
all_annotations = full_annotations.sort_values(
        ["fasta", "scaffold", "gene_position"]
    )

# merge gene files
annotate_bins.merge_files(
    [i.genes_fna_loc for i in annotations_list if i is not None],
    contig_fna,
)
annotate_bins.merge_files(
    [i.genes_faa_loc for i in annotations_list if i is not None],
    contig_faa,
)
annotate_bins.merge_files(
    [i.scaffolds_loc for i in annotations_list if i is not None],
    annot_contigs,
)
annotate_bins.merge_files(
    [i.gff_loc for i in annotations_list if i is not None],
    contig_gff,
    True,
)

all_annotations.drop(columns=['file_header']).to_csv(output_annot, sep="\t")
shutil.rmtree(temp_outdir)
print("Yay! It's done!", file=sys.stderr)
