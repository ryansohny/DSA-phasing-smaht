# Process each input file individually
rule extract_fastq:
    input:
        bam=get_bam,
    output:
        fastq=pipe("temp/{sm}.{file_idx}.fastq"),
    conda:
        DEFAULT_ENV
    threads: 8
    params:
        reference=lambda wc: (
            f"--reference {config['cram_reference']}"
            if config.get("cram_reference")
            else ""
        ),
    shell:
        'samtools fastq -@ {threads} {params.reference} -T "*" {input.bam} > {output.fastq}'


rule align:
    input:
        dsa=get_dsa,
        fastq=rules.extract_fastq.output.fastq,
        bam=get_bam,
    output:
        bam=pipe("temp/{sm}.{file_idx}.bam"),
    conda:
        DEFAULT_ENV
    resources:
        runtime=12 * 60,
        mem_mb=MAX_THREADS * 1024,
    params:
        sample=bam_header_sm_settings,
        mm2_preset=get_mm2_preset,
        mm2_extra_opts=config.get("mm2_extra_options", ""),
        pg_carry=pg_carry,
    threads: MAX_THREADS
    shell:
        "minimap2"
        " -t {threads}"
        " --secondary=no -I 8G --eqx --cs -Y -y"
        " -ax {params.mm2_preset}"
        " {params.mm2_extra_opts}"
        " {input.dsa} {input.fastq}"
        " | rb add-rg -u {params.sample} -t {threads} {input.bam}"
        " | {params.pg_carry}"
        " > {output.bam}"


rule align_illumina:
    input:
        cram=get_bam,
        dsa=get_dsa,
    output:
        bam=pipe("temp/{sm}.{file_idx}.illumina.bam"),
    conda:
        DEFAULT_ENV
    threads: MAX_THREADS
    resources:
        runtime=24 * 60,
        mem_mb=MAX_THREADS * 1024,
        tmpdir=config.get("tmpdir", "/tmp"),
    params:
        bwa_extra=config.get("bwa_extra_options", ""),
        rg=lambda wc: (
            f"@RG\\tID:{wc.sm}.{wc.file_idx}"
            f"\\tSM:{wc.sm}\\tLB:{wc.sm}\\tPL:ILLUMINA"
        ),
    shell:
        r"""
        samtools collate -u -O --threads {threads} {input.cram} \
          | samtools fastq -n - \
          | bwa mem -p -t {threads} \
                -k 20 -w 105 -d 105 -r 1.3 -c 12000 \
                -A 1 -B 4 -O 6 -E 1 -L 6 -U 18 \
                -Y -K 100000000 \
                -R "{params.rg}" \
                {params.bwa_extra} \
                {input.dsa} - \
          | samblaster --acceptDupMarks --addMateTags \
          > {output.bam}
        """


rule haplotag_and_sort:
    input:
        dsa=get_dsa,
        bam=get_pre_haplotag_input,
    output:
        assignments=read_assignment_result(),
        cram=temp("temp/{sm}.{file_idx}.dsa.cram"),
        crai=temp("temp/{sm}.{file_idx}.dsa.cram.crai"),
    conda:
        DEFAULT_ENV
    threads: 8
    resources:
        mem_mb=(8 * 8 + 8) * 1024,
    params:
        min_mapq=config.get("min_mapq", 1),
        script=workflow.source_path("../scripts/haplotag-reads-by-asm.py"),
        sort_memory=8,  # GB per thread
        h1_tag=get_h1_tag,
        h2_tag=get_h2_tag,
        reset_mapq=lambda wc: (
            f"--reset-mapq {config['reset_mapq']}" if config.get("reset_mapq") else ""
        ),
        reset_mapq_before=(
            "--reset-mapq-before" if config.get("reset_mapq_before", False) else ""
        ),
    shell:
        "python {params.script} {input.bam} - {output.assignments}"
        " -t {threads} -m {params.min_mapq}"
        " --hap1-tag {params.h1_tag} --hap2-tag {params.h2_tag}"
        " {params.reset_mapq} {params.reset_mapq_before}"
        " | samtools sort -u -@ {threads} -m {params.sort_memory}G"
        " -T temp/{wildcards.sm}.{wildcards.file_idx}.sort"
        # minimap2 runs with --cs instead of --MD (they are mutually exclusive),
        # so no record carries MD and store_md=1 has nothing to keep. calmd
        # computes it here; -Q suppresses a per-read NM-mismatch warning that
        # would otherwise flood the log on a multi-million-read cell.
        " | samtools calmd -Q -u - {input.dsa}"
        " | samtools view -C -@ {threads} -T {input.dsa}"
        "  --output-fmt-option embed_ref=1"
        "  --output-fmt-option store_md=1"
        "  --output-fmt-option store_nm=1"
        "  --write-index -o {output.cram}"


# For ONT: run modkit on each file individually
rule modkit:
    input:
        cram=rules.haplotag_and_sort.output.cram,
        dsa=get_dsa,
    output:
        aln=temp("temp/{sm}.{file_idx}.modkit.dsa.bam"),
    log:
        "results/modkit/{sm}.{file_idx}.modkit.log",
    conda:
        DEFAULT_ENV
    resources:
        runtime=24 * 60,
        mem_mb=16 * 1024,
    threads: 8
    params:
        ft_nuc=config.get("ft_nuc_params", ""),
    shell:
        "modkit call-mods --log-filepath {log} -t {threads} -p 0.1 {input.cram} -"
        " | ft add-nucleosomes -t {threads} {params.ft_nuc} - {output.aln}"


rule fire:
    input:
        cram=get_fire_input,
        dsa=get_dsa,
    output:
        cram=temp("temp/{sm}.{file_idx}.fire.dsa.cram"),
        crai=temp("temp/{sm}.{file_idx}.fire.dsa.cram.crai"),
    conda:
        DEFAULT_ENV
    threads: 16
    resources:
        runtime=12 * 60,
        mem_mb=16 * 1024,
    params:
        use_ont=lambda wc: "--ont" if is_ont(wc) else "",
        # PacBio inputs whose m6A came without nucleosomes (on-instrument m6A,
        # ft >= 0.13 predict-m6a): call them here, since ft fire needs them.
        add_nuc=lambda wc, input, threads: (
            f"ft add-nucleosomes -u -t {threads} {config.get('ft_nuc_params', '')} {input.cram} - |"
            if needs_nucleosomes(wc)
            else ""
        ),
        fire_in=lambda wc, input: "-" if needs_nucleosomes(wc) else input.cram,
    shell:
        """
        {params.add_nuc} ft fire -u -t {threads} {params.use_ont} {params.fire_in} \
            | samtools view -C -@ {threads} -T {input.dsa} \
                --output-fmt-option embed_ref=1 \
                --output-fmt-option store_md=1 \
                --output-fmt-option store_nm=1 \
                --write-index -o {output.cram}
        """


# Merge all files for a sample (after FIRE)
rule merge_sample:
    input:
        crams=get_crams_to_merge,
        crais=get_crais_to_merge,
        dsa=get_dsa,
    output:
        cram="results/{sm}-{aligner}_DSA.aligned.sorted.cram",
        crai="results/{sm}-{aligner}_DSA.aligned.sorted.cram.crai",
    wildcard_constraints:
        aligner=r"(minimap2|bwa)_[0-9][0-9.]*",
    conda:
        DEFAULT_ENV
    threads: 16
    resources:
        mem_mb=16 * 1024,
    run:
        # If only one file, just copy it instead of merging
        if len(input.crams) == 1:
            shell("cp {input.crams[0]} {output.cram}")
            shell("cp {input.crais[0]} {output.crai}")
        else:
            # Multiple files: merge them
            shell(
                "samtools merge -@ {threads} --write-index"
                " --reference {input.dsa}"
                " --output-fmt cram"
                " --output-fmt-option embed_ref=1"
                " --output-fmt-option store_md=1"
                " --output-fmt-option store_nm=1"
                " -o {output.cram}"
                " {input.crams}"
            )


rule qc_fiberseq:
    """Fiber-seq QC: ft validate + ft qc --acf."""
    input:
        cram=get_final_cram,
    output:
        txt="results/{sm}.qc.tbl.gz",
    log:
        "results/validate/{sm}.log",
    wildcard_constraints:
        sm=FIBERSEQ_SMS,
    conda:
        DEFAULT_ENV
    resources:
        runtime=12 * 60,
        mem_mb=16 * 1024,
    threads: 16
    shell:
        """
        ft validate {input.cram} &> {log}
        ft qc --acf -t {threads} {input.cram} {output.txt}
        """


rule qc_illumina:
    """Illumina QC: samtools flagstat."""
    input:
        cram=get_final_cram,
    output:
        flagstat="results/{sm}.flagstat.txt",
    wildcard_constraints:
        sm=ILLUMINA_SMS,
    conda:
        DEFAULT_ENV
    resources:
        runtime=12 * 60,
        mem_mb=8 * 1024,
    threads: 8
    shell:
        "samtools flagstat -@ {threads} {input.cram} > {output.flagstat}"


# realign to shared reference if provided
rule realign_to_shared_ref:
    input:
        ref=SHARED_REF,
        bam=get_final_cram,
    output:
        cram="results/{sm}.shared.ref.cram",
        crai="results/{sm}.shared.ref.cram.crai",
    wildcard_constraints:
        sm="|".join([s for s in SMs if MANIFEST[s]["platform"] != "illumina"]) or r"(?!.*)",
    conda:
        DEFAULT_ENV
    resources:
        runtime=12 * 60,
        mem_mb=(MAX_THREADS * 4 + 8) * 1024,
    params:
        sort_memory=3,  # GB per thread
        sample=bam_header_sm_settings,
        mm2_preset="'lr:hq'",  # shared-ref realignment always uses lr:hq
        mm2_extra_opts=config.get("mm2_extra_options", ""),
        pg_carry=pg_carry,
    threads: MAX_THREADS
    shell:
        "mkdir -p temp && minimap2"
        " -t {threads}"
        " --secondary=no -I 8G --eqx --cs -Y -y"
        " -ax {params.mm2_preset}"
        " {params.mm2_extra_opts}"
        ' {input.ref} <(samtools fastq -@ {threads} -T "*" {input.bam})'
        " | rb add-rg -u {params.sample} -t {threads} {input.bam}"
        " | {params.pg_carry}"
        " | samtools sort -u -@ {threads} -m {params.sort_memory}G"
        " -T temp/{wildcards.sm}.shared.sort"
        " | samtools calmd -Q -u - {input.ref}"  # see rule haplotag_and_sort
        " | samtools view -C -@ {threads} -T {input.ref}"
        "  --output-fmt-option embed_ref=1"
        "  --output-fmt-option store_md=1"
        "  --output-fmt-option store_nm=1"
        "  --write-index -o {output.cram}"


rule realign_to_shared_ref_illumina:
    input:
        ref=SHARED_REF,
        bam=get_final_cram,
    output:
        cram="results/{sm}.shared.ref.cram",
        crai="results/{sm}.shared.ref.cram.crai",
    wildcard_constraints:
        sm="|".join([s for s in SMs if MANIFEST[s]["platform"] == "illumina"]) or r"(?!.*)",
    conda:
        DEFAULT_ENV
    threads: MAX_THREADS
    resources:
        runtime=24 * 60,
        mem_mb=(MAX_THREADS * 4 + 8) * 1024,
        tmpdir=config.get("tmpdir", "/tmp"),
    params:
        sort_memory=3,
        bwa_extra=config.get("bwa_extra_options", ""),
        rg=lambda wc: (
            f"@RG\\tID:{wc.sm}\\tSM:{wc.sm}\\tLB:{wc.sm}\\tPL:ILLUMINA"
        ),
    shell:
        r"""
        mkdir -p temp
        samtools collate -u -O --threads {threads} {input.bam} \
          | samtools fastq -n - \
          | bwa mem -p -t {threads} \
                -k 20 -w 105 -d 105 -r 1.3 -c 12000 \
                -A 1 -B 4 -O 6 -E 1 -L 6 -U 18 \
                -Y -K 100000000 \
                -R "{params.rg}" \
                {params.bwa_extra} \
                {input.ref} - \
          | samblaster --acceptDupMarks --addMateTags \
          | samtools sort -u -@ {threads} -m {params.sort_memory}G -T temp/{wildcards.sm}.shared.sort \
          | samtools view -C -@ {threads} -T {input.ref} \
              --output-fmt-option embed_ref=1 \
              --output-fmt-option store_md=1 \
              --output-fmt-option store_nm=1 \
              --write-index -o {output.cram}
        """
