#TODO: Work on a way to include alternate gene prediction tools to Prodigal (preferably one that's domain-agnostic
rule dereplicate_bins:
    input:
        filt_paths=rules.bin_filter_summary.output.filt_paths,
        stats_csv=rules.bin_filter_summary.output.stats_csv
    params:
        completion=rules.filter_bins.params.completion_cutoff,
        contam=rules.filter_bins.params.contam_cutoff,
        outdir="output/refine_bins/dereplicated_bins"
    output:
        derep_fasta="output/refine_bins/dereplicated_bins/dereplicated_bins.fa",
        derep_bins=directory("output/refine_bins/dereplicated_bins/dereplicated_genomes"),
        clust_reps="output/refine_bins/dereplicated_bins/data_tables/Wdb.csv",
        clusters="output/refine_bins/dereplicated_bins/data_tables/Cdb.csv"
    threads:
        config['threads']['dereplicate_bins']
    conda:
        "../env/annotate_bins.yaml"
    benchmark:
        "output/benchmarks/refine_bins/dereplicate_bins/dereplicate_bins_benchmark.txt"
    log:
        "output/logs/refine_bins/dereplicate_bins/dereplicate_bins.log"
    shell:
        """
        dRep dereplicate {params.outdir} -g {input.filt_paths} \
        --S_algorithm skani -sa 0.95 -nc 0.3 -p {threads} \
        -comp {params.completion} -con {params.contam} --genomeInfo {input.stats_csv} \
        2> {log} 1>&2

        # Representative bins are concatenated together into a single file
        for f in {params.outdir}/dereplicated_genomes/*.fa; do
            filename="${{f##*/}}"
            awk -v name="${{filename%.fa}}" '/^>/ {{$0=">"name"_"substr($0,2)}} 1' "$f" >> {params.outdir}/dereplicated_bins.fa
        done
        """

# In case the environment needs to be recreated but the database is already downloaded, run
# conda env config vars set GTDBTK_DATA_PATH="path/to/gtdb/db" to set the env variable
rule annotate_bin_taxonomy:
    input: 
        db=rules.download_gtdbtk_db.output,
        bins=rules.dereplicate_bins.output.derep_bins
    params:
        outdir="output/annotate_bins/annotate_bin_taxonomy",
        bactfile="output/annotate_bins/annotate_bin_taxonomy/classify/gtdbtk.bac120.summary.tsv",
        arcfile="output/annotate_bins/annotate_bin_taxonomy/classify/gtdbtk.ar53.summary.tsv",
        db_path=rules.download_gtdbtk_db.params,
    output:
        "output/annotate_bins/annotate_bin_taxonomy/gtdbtk_summary.tsv"
    benchmark:
        "output/benchmarks/annotate_bins/annotate_taxonomy/annotate_taxonomy_benchmark.txt"
    log:
        "output/logs/annotate_bins/annotate_bin_taxonomy/annotate_bin_taxonomy.log"
    conda:
        "../env/annotate_bins.yaml"
    threads:
        config['threads']['gtdbtk']
    shell:
        """
        GTDBTK_DATA_PATH={params.db_path} \
        gtdbtk classify_wf --genome_dir {input.bins} \
        --out_dir {params.outdir} \
        -x fa --pplacer_cpus {threads} --cpus {threads} \
        2> {log} 1>&2

        # If an archaea summary file exists, it is concatenated with the bacteria summary to the final output file
        cp {params.bactfile} {output}
        if [ -f {params.arcfile} ]; then
           tail -n +1 {params.arcfile} >> {output}
        fi
        """

# TODO: Add a rule before this that selects the best assembler and concatenates the assemblies together.
# That can use the bash code below to accomplish the same thing.
rule predict_genes_prodigal:
    input:
        contigs = lambda wildcards: f"output/assemble/{selected_assembler}/{wildcards.contig_sample}.contigs.fasta"
    output:
        gff="output/refine_bins/predict_genes/{contig_sample}_predicted_genes.gff",
        faa="output/refine_bins/predict_genes/{contig_sample}_predicted_genes.faa",
        fna="output/refine_bins/predict_genes/{contig_sample}_predicted_genes.fna"
    conda:
        "../env/annotate_bins.yaml"
    benchmark:
        "output/benchmarks/refine_bins/predict_genes/{contig_sample}_predict_genes_benchmark.txt"
    log:
        "output/logs/refine_bins/predict_genes/{contig_sample}_predict_genes.log"
    threads:
        1
    shell:
        """
        prodigal -i {input.contigs} -f gff -p meta -a {output.faa} -d {output.fna} -o {output.gff} \
        2> {log} 1>&2
        """

rule dereplicate_genes:
    input:
        fnas = lambda wildcards: expand("output/refine_bins/predict_genes/{contig_sample}_predicted_genes.fna",
                                            contig_sample = contig_pairings.keys()),
        faas = lambda wildcards: expand("output/refine_bins/predict_genes/{contig_sample}_predicted_genes.faa",
                                            contig_sample = contig_pairings.keys()),
    params:
        prefix="output/refine_bins/dereplicated_genes/dereplicated_genes",
        tempdir="output/refine_bins/temp",
        basedir="output/refine_bins/predict_genes",
        contig_sample = contig_groups,
        sim_method=config['params']['derep_gene_sim_method']
    output:
        derep_fna = "output/refine_bins/dereplicated_genes/dereplicated_genes_rep_seq.fna",
        derep_faa = "output/refine_bins/dereplicated_genes/dereplicated_genes_rep_seq.faa",
        derep_clust = "output/refine_bins/dereplicated_genes/dereplicated_genes_cluster.tsv",
        concat_fna = "output/refine_bins/dereplicated_genes/concatenated_genes.fna",
        concat_faa = "output/refine_bins/dereplicated_genes/concatenated_genes.faa",
        split_fastadir = directory("output/refine_bins/dereplicated_genes/dereplicated_gene_fastas")
    benchmark:
        "output/benchmarks/refine_bins/dereplicate_genes/dereplicate_genes_benchmark.txt"
    log:
        "output/logs/refine_bins/dereplicate_genes/dereplicate_genes.log"
    conda:
        "../env/annotate_bins.yaml"
    threads:
        config['threads']['dereplicate_bins']
    script:
        "../scripts/dereplicate_genes.py"

# This tool has been AWFUL to use, especially during the database setup. Best solution is to just use an
# existing DRAM database if possible. If really needed, can download a pre-formatted database from here:
# https://github.com/WrightonLabCSU/DRAM/tree/dev
rule annotate_genes:
    input:
        db=rules.build_dram_db.output,
        derep_genes=rules.dereplicate_genes.output.split_fastadir,
    params:
        db_path=rules.build_dram_db.params.db_path,
        outdir='output/annotate_bins/annotate_genes'
    output:
        "output/annotate_bins/annotate_genes/annotations.tsv",
    log:
        "output/logs/annotate_bins/annotate_genes/annotate_genes.log"
    benchmark:
        "output/benchmarks/annotate_bins/annotate_genes/annotate_genes_benchmark.txt"
    conda:
        "../env/annotate_bins.yaml"
    threads:
        config['threads']['dram']
    shell:
        """
        rm -rf {params.outdir}
        DRAM.py annotate_genes -i "{input.derep_genes}/*.faa" -o {params.outdir} \
        --config_loc {params.db_path}/dram_configfile.json \
        --threads {threads} --use_vogdb \
        --custom_db_name methyl --custom_fasta_loc {params.db_path}/methyl/methylotrophy.faa \
        --custom_hmm_name camper --custom_hmm_loc {params.db_path}/camper/hmm/camper.hmm \
        --custom_hmm_name canthyd --custom_hmm_loc {params.db_path}/canthyd/hmm/cant_hyd.hmm \
        --custom_hmm_name fegenie --custom_hmm_loc {params.db_path}/fegenie/fegenie.hmm \
        --custom_hmm_name sulfur --custom_hmm_loc {params.db_path}/sulfur/sulfur.hmm \
        --custom_hmm_cutoffs_loc {params.db_path}/camper/hmm/custom_camper_hmm_scores.tsv \
        --custom_hmm_cutoffs_loc {params.db_path}/canthyd/hmm/CANT_HYD_HMM_scores.tsv \
        2> {log} 1>&2
        """

rule annotate_contigs:
    input:
        annotations = rules.annotate_genes.output,
        gene_clust = rules.dereplicate_genes.output.derep_clust,
        concat_fasta = rules.dereplicate_genes.output.concat_fna,
        contigs = expand("output/assemble/{selected_assembler}/{contig_sample}.contigs.fasta",
                                            selected_assembler = selected_assembler,
                                            contig_sample = contig_pairings.keys()),
        faas = expand("output/refine_bins/predict_genes/{contig_sample}_predicted_genes.faa",
                                            contig_sample = contig_pairings.keys()),
        fnas = expand("output/refine_bins/predict_genes/{contig_sample}_predicted_genes.fna",
                                            contig_sample = contig_pairings.keys()),
        gffs = expand("output/refine_bins/predict_genes/{contig_sample}_predicted_genes.gff",
                                            contig_sample = contig_pairings.keys()),
    params:
        contig_samples = contig_groups,
        outdir = "output/annotate_bins/annotate_contigs",
        tempdir = "output/annotate_bins/annotate_contigs_temp"
    output:
        annotations="output/annotate_bins/annotate_contigs/annotations.tsv",
        annot_contigs="output/annotate_bins/annotate_contigs/scaffolds.fna",
        contig_faa="output/annotate_bins/annotate_contigs/genes.faa",
        contig_fna="output/annotate_bins/annotate_contigs/genes.fna",
        contig_gff="output/annotate_bins/annotate_contigs/genes.gff",
    log:
        "output/logs/annotate_bins/annotate_contigs/annotate_contigs.log"
    benchmark:
        "output/benchmarks/annotate_bins/annotate_contigs/annotate_contigs_benchmark.txt"
    conda:
        "../env/annotate_bins.yaml"
    threads:
        1
    script:
        "../scripts/annotate_contigs.py"

rule annotate_contig_pathways:
    input:
        annotations=rules.annotate_contigs.output.annotations,
    params:
        outdir="output/annotate_bins/annotate_contig_pathways",
        db_path=rules.build_dram_db.params.db_path,
    output:
        genome_stats="output/annotate_bins/annotate_contig_pathways/genome_stats.tsv",
        metab_summary="output/annotate_bins/annotate_contig_pathways/metabolism_summary.xlsx",
        products="output/annotate_bins/annotate_contig_pathways/product.tsv"
    log:
        "output/logs/annotate_bins/annotate_contig_pathways/annotate_pathways.log"
    benchmark:
        "output/benchmarks/annotate_bins/annotate_contig_pathways/annotate_contig_pathways_benchmark.txt"
    conda:
        "../env/annotate_bins.yaml"
    threads:
        1
    shell:
        """
        rm -rf {params.outdir}
        DRAM.py distill -i {input.annotations} -o {params.outdir} \
        --distillate_gene_names --config_loc {params.db_path}/dram_configfile.json \
        --custom_distillate {params.db_path}/distillation/methylotrophy_distillate.tsv \
        --custom_distillate {params.db_path}/distillation/CAMPER_distillate.tsv \
        2> {log} 1>&2
        """

rule annotate_bins:
    input:
        contigs2bins=expand(rules.run_DAS_Tool.output.contigs2bin,
                                               mapper=selected_mapper,
                                               contig_sample=contig_pairings.keys()),
        annot_contigs=rules.annotate_contigs.output.annot_contigs,
        contig_faa=rules.annotate_contigs.output.contig_faa,
        contig_fna=rules.annotate_contigs.output.contig_fna,
        contig_gff=rules.annotate_contigs.output.contig_gff,
        clust_reps=rules.dereplicate_bins.output.clust_reps,
        clusters=rules.dereplicate_bins.output.clusters,
        annot=rules.annotate_contigs.output.annotations,
        bin_stats=rules.bin_filter_summary.output.stats_tsv,
        taxonomy=rules.annotate_bin_taxonomy.output,
    params:
        outdir="output/annotate_bins/annotate_bins"
    output:
        binned_contigs="output/annotate_bins/annotate_bins/scaffolds.fna",
        bin_faa="output/annotate_bins/annotate_bins/genes.faa",
        bin_fna="output/annotate_bins/annotate_bins/genes.fna",
        bin_gff="output/annotate_bins/annotate_bins/genes.gff",
        annotations="output/annotate_bins/annotate_bins/bin_annotations.tsv",
        trnas="output/annotate_bins/annotate_bins/bin_trnas.tsv",
        rrnas="output/annotate_bins/annotate_bins/bin_rrnas.tsv",
    log:
        "output/logs/annotate_bins/annotate_bins/annotate_bins.log"
    benchmark:
        "output/benchmarks/annotate_bins/annotate_bins/annotate_bins_benchmark.txt"
    conda:
        "../env/annotate_bins.yaml"
    threads:
        config['threads']['dereplicate_bins']
    script:
        "../scripts/annotate_bins.py"

rule annotate_bin_pathways:
    input:
        annotations=rules.annotate_bins.output.annotations,
        trnas=rules.annotate_bins.output.trnas,
        rrnas=rules.annotate_bins.output.rrnas,
    params:
        outdir="output/annotate_bins/annotate_bin_pathways",
        db_path=rules.build_dram_db.params.db_path,
    output:
        genome_stats="output/annotate_bins/annotate_bin_pathways/genome_stats.tsv",
        metab_summary="output/annotate_bins/annotate_bin_pathways/metabolism_summary.xlsx",
        products="output/annotate_bins/annotate_bin_pathways/product.tsv"
    log:
        "output/logs/annotate_bins/annotate_bin_pathways/annotate_pathways.log"
    benchmark:
        "output/benchmarks/annotate_bins/annotate_bin_pathways/annotate_bin_pathways_benchmark.txt"

    conda:
        "../env/annotate_bins.yaml"
    threads:
        1
    shell:
        """
        rm -rf {params.outdir}
        DRAM.py distill -i {input.annotations} -o {params.outdir} \
        --distillate_gene_names --config_loc {params.db_path}/dram_configfile.json \
        --rrna_path {input.rrnas} --trna_path {input.trnas} \
        --custom_distillate {params.db_path}/distillation/methylotrophy_distillate.tsv \
        --custom_distillate {params.db_path}/distillation/CAMPER_distillate.tsv \
        2> {log} 1>&2
        """
