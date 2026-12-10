from os.path import splitext
import pathlib

#host_filepath = pathlib.Path(config['user_paths']['genome_db_path']).glob(f"{config['host_filter_accn']}*.fna.gz")

rule fastqc_pre_trim:
    input:
        # These wildcard variables (wildcards.sample, etc) have to be the same as the output wildcards for some reason.
        # Also, snakemake doesn't care if you change the wildcard names between rules (like changing {sample} to {bob}).
        # So the wildcards must be carried up from the rules below, meaning that they're definined elsewhere (not here).
        # And the lambda is for accessing the values stored in the wildcards, which are then used as inputs to get_read.
        # Basically, this returns the actual filepath for each (sample,unit,read) combo that snakemake iterates over.
        lambda wildcards: get_read(wildcards.read_sample,
                                   wildcards.unit,
                                   wildcards.read)
    params:
        extra="--quiet"
    output:
        html="output/qc/fastqc_pre_trim/{read_sample}.{unit}.{read}.html",
        zip="output/qc/fastqc_pre_trim/{read_sample}.{unit}.{read}_fastqc.zip" #  the suffix _fastqc.zip is necessary for multiqc to find the file. If not using multiqc, you are free to choose an arbitrary filename
    params: ""
    benchmark:
        "output/benchmarks/qc/fastqc_pre_trim/{read_sample}.{unit}.{read}_benchmark.txt"
    threads:
        config['threads']['fastqc']
    wrapper:
        "v9.20.0/bio/fastqc"

rule cutadapt_pe:
    input:
        lambda wildcards: get_read(wildcards.read_sample,
                                   wildcards.unit,
                                   'R1'),
        lambda wildcards: get_read(wildcards.read_sample,
                                   wildcards.unit,
                                   'R2')
    output:
        fastq1=temp("output/qc/cutadapt_pe/{read_sample}.{unit}.R1.fastq.gz"),
        fastq2=temp("output/qc/cutadapt_pe/{read_sample}.{unit}.R2.fastq.gz"),
        qc="output/logs/qc/cutadapt_pe/{read_sample}.{unit}.txt"
    params:
        adapters=f"-a {config['params']['cutadapt']['adapter']}" if '-a' not in config['params']['cutadapt']['adapter'] \
            else config['params']['cutadapt']['adapter'],
        extra=config["params"]["cutadapt"]['other']
    benchmark:
        "output/benchmarks/qc/cutadapt_pe/{read_sample}.{unit}_benchmark.txt"
    log:
        "output/logs/qc/cutadapt_pe/{read_sample}.{unit}.log"
    threads:
        config['threads']['cutadapt_pe']
    wrapper:
        "v9.20.0/bio/cutadapt/pe"

rule fastqc_post_trim:
    input:
        "output/qc/cutadapt_pe/{read_sample}.{unit}.{read}.fastq.gz"
    output:
        html="output/qc/fastqc_post_trim/{read_sample}.{unit}.{read}.html",
        zip="output/qc/fastqc_post_trim/{read_sample}.{unit}.{read}_fastqc.zip" # the suffix _fastqc.zip is necessary for multiqc to find the file. If not using multiqc, you are free to choose an arbitrary filename
    benchmark:
        "output/benchmarks/qc/fastqc_post_trim/{read_sample}.{unit}.{read}_benchmark.txt"
    params:
        extra="--quiet"
    benchmark:
        "output/benchmarks/qc/fastqc_post_trim/{read_sample}_{unit}_{read}_benchmark.txt"
    threads:
        config['threads']['fastqc']
    wrapper:
        "v9.20.0/bio/fastqc"

rule merge_units:
    input:
        lambda wildcards: expand("output/qc/cutadapt_pe/{read_sample}.{sequnit}.{read}.fastq.gz",
                                 read_sample=wildcards.read_sample,
                                 sequnit=list(units_table.loc[wildcards.read_sample].index),
                                 read=wildcards.read)
    output:
        temp("output/qc/merge_units/{read_sample}.combined.{read}.fastq.gz")
    benchmark:
        "output/benchmarks/qc/merge_units/{read_sample}.combined.{read}_benchmark.txt"
    log:
        "output/logs/qc/merge_units/{read_sample}.combined.{read}.log"
    params: ""
    log:
        "output/logs/qc/merge_units/{read_sample}_combined_{read}.log"
    benchmark:
        "output/benchmarks/qc/merge_units/{read_sample}_combined_{read}_benchmark.txt"
    threads: 1
    shell: "cat {input} > {output}"

def get_host_prefix(wildcards):
    with checkpoints.create_genome_metadata.get(**wildcards).output[0].open() as f:
        genome_meta = pd.read_csv(f, sep='\t', header=0, na_filter=False, usecols=['assembly_accession', 'asm_name'])
        host_accn=genome_meta['assembly_accession'].values == config['host_filter_accn']
        filtered_meta=genome_meta[host_accn]
        host_prefix=filtered_meta['assembly_accession'].values[0] + '_' + filtered_meta['asm_name'].values[0]
        return join(config['user_paths']['genome_db_path'], f"{host_prefix}_genomic.fna.gz")

rule host_bowtie2_build:
    input:
        get_host_prefix
    output:
        multiext(join(config['user_paths']['host_build_path'], config['host_filter_accn']),
                 ".1.bt2",
                 ".2.bt2",
                 ".3.bt2",
                 ".4.bt2",
                 ".rev.1.bt2",
                 ".rev.2.bt2") if config['host_filter_accn'] else []
    log:
        "output/logs/qc/host_bowtie2_build/host_bowtie2_build.log"
    benchmark:
        "output/benchmarks/qc/host_bowtie2_build/host_bowtie2_build_benchmark.txt"
    conda:
        "../env/qc.yaml"
    params:
        extra="",  # optional parameters
        buildpath=config['user_paths']['host_build_path'],
        host_accn=config['host_filter_accn'],
        genome_db=config['user_paths']['genome_db_path']
    threads:
        config['threads']['bowtie2_build']
    shell:
        """
        bowtie2-build --threads {threads} {params.extra} \
        {params.genome_db}/{params.host_accn}*.fna.gz {params.buildpath}/{params.host_accn} \
        2> {log} 1>&2
        """

rule host_filter:
    """
    Performs host read filtering on paired end data using Bowtie and Samtools/
    BEDtools.

    Also requires an indexed reference (path specified in config).

    First, uses Bowtie output piped through Samtools to only retain read pairs
    that are never mapped (either concordantly or just singly) to the indexed
    reference genome. Fastqs from this are gzipped into matched forward and
    reverse pairs.

    Unpaired forward and reverse reads are simply run through Bowtie and
    non-mapping gzipped reads output.

    All piped output first written to localscratch to avoid tying up filesystem.
    """
    input:
        # Does a conditional branch. If merge_units was performed, look there for reads.
        # Otherwise, look in the cutadapt_pe directory.
        fastq1=branch(condition = lambda wildcards: decide_unit_merge(wildcards.read_sample),
                      then = "output/qc/merge_units/{read_sample}.combined.R1.fastq.gz",
                      otherwise = "output/qc/cutadapt_pe/{read_sample}.reads.R1.fastq.gz"
        ),
        fastq2=branch(condition = lambda wildcards: decide_unit_merge(wildcards.read_sample),
                      then = "output/qc/merge_units/{read_sample}.combined.R2.fastq.gz",
                      otherwise = "output/qc/cutadapt_pe/{read_sample}.reads.R2.fastq.gz"
        ),
        db=rules.host_bowtie2_build.output
    output:
        nonhost_R1="output/qc/host_filter/nonhost/{read_sample}.R1.fastq.gz",
        nonhost_R2="output/qc/host_filter/nonhost/{read_sample}.R2.fastq.gz",
        host="output/qc/host_filter/host/{read_sample}.bam",
    params:
        ref=join(config['user_paths']['host_build_path'], config['host_filter_accn']) if config['host_filter_accn'] else []
    conda:
        "../env/qc.yaml"
    threads:
        config['threads']['host_filter']
    log:
        "output/logs/qc/host_filter/{read_sample}.log"
    benchmark:
        "output/benchmarks/qc/host_filter/{read_sample}_benchmark.txt"
    shell:
        """
        # Map reads against reference genome
        bowtie2 -p {threads} -x {params.ref} \
          -1 {input.fastq1} -2 {input.fastq2} \
          --un-conc-gz {wildcards.read_sample}_nonhost \
          --no-unal \
          2> {log} | samtools view -bS - > {output.host}

        # rename nonhost samples
        mv {wildcards.read_sample}_nonhost.1 output/qc/host_filter/nonhost/{wildcards.read_sample}.R1.fastq.gz
        mv {wildcards.read_sample}_nonhost.2 output/qc/host_filter/nonhost/{wildcards.read_sample}.R2.fastq.gz
        """

rule fastqc_post_host:
    input:
        "output/qc/host_filter/nonhost/{read_sample}.{read}.fastq.gz"
    output:
        html="output/qc/fastqc_post_host/{read_sample}.{read}.html",
        zip="output/qc/fastqc_post_host/{read_sample}.{read}_fastqc.zip" # the suffix _fastqc.zip is necessary for multiqc to find the file. If not using multiqc, you are free to choose an arbitrary filename
    benchmark:
        "output/benchmarks/qc/fastqc_post_host/{read_sample}.{read}_benchmark.txt"
    params:
        extra="--quiet"
    threads:
        config['threads']['fastqc']
    wrapper:
        "v9.20.0/bio/fastqc"

rule multiqc:
    input:
        # The "reads" and "samples" vars were defined in the main snakefile (Snakefile.smk).
        # units_table (i.e., units) is a multi-index dataframe, with the first item in the index tuple
        # corresponding to the Sample_ID, and the second corresponding to the Unit_ID.
        # The values here are carried to the top of the file and used for the get_read function.
        lambda wildcards: expand("output/qc/fastqc_pre_trim/{units[0]}.{units[1]}.{read}.html",
               units=units, read=reads),
        lambda wildcards: expand("output/logs/qc/cutadapt_pe/{units[0]}.{units[1]}.txt",
                       units=units),
        lambda wildcards: expand("output/qc/fastqc_post_trim/{units[0]}.{units[1]}.{read}.html",
                       units=units, read=reads),
        lambda wildcards: expand("output/qc/fastqc_post_host/{units[0]}.{read}.html",
               units=units, read=reads) if config['host_filter_accn'] else [],
        # Apparently this variable is optional, because 
        # commenting it out doesn't change the workflow.
        # Though it's probably important for multiqc to
        # work properly.
        lambda wildcards: expand(rules.host_filter.log,
                                 read_sample=samples) if config['host_filter_accn'] else []
    output:
        "output/qc/multiqc/multiqc.html"
    params:
        "--dirs " + config['params']['multiqc']  # Optional: extra parameters for multiqc.
    log:
        "output/logs/qc/multiqc/multiqc.log"
    benchmark:
        "output/benchmarks/qc/multiqc/multiqc_benchmark.txt"
    wrapper:
        "v9.20.0/bio/multiqc"
