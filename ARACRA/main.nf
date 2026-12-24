#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

def _totalCores    = Runtime.runtime.availableProcessors()

// ── Direct analysis mode: skip straight to DESeq2/DRomics ──
params.count_matrix     = null
params.run_name         = null
params.treatment        = "Bisphenol A"
params.control          = "Control"
params.run_deg          = true
params.run_dromics      = true
params.fdr_strict       = 0.01
params.fdr_relaxed      = 0.05
params.log2fc_threshold = 1.0
params.read_threshold   = 1000000
params.dr_fdr           = 0.05
params.dr_criterion     = "AIC"
params.perform_bmd      = true
params.bmd_bootstrap    = false
params.dr_select_method = "quadratic"
params.dr_transfo_method = "auto"
params.dr_bmd_z         = 1.0
params.dr_bmd_x         = 10.0
params.dr_niter         = 1000
params.exclude_samples  = ""
// ── Sample QC (technical metrics + replicate concordance) ──
params.gini_cutoff       = 0.95   // 0.95 TempO-Seq, 0.99 RNA-seq
params.min_unique_pct    = 50     // Layer 1: flag samples below this % uniquely mapped (R-ODAF)
params.qc_library_flags  = true   // false = EPA library QC (app) owns Ncov5/Nsig80/Gini
params.qc_iqr_k          = 3      // IQR multiplier for Ncov5 / Nsig80 / replicate-r fences
params.group_tree_height = 0      // R-ODAF within-dose dendrogram cut (e.g. 0.2); 0 = off
params.qc_ref_counts     = ""     // full-study counts for study-wide fences
params.qc_ref_metadata   = ""     // full-study metadata for study-wide fences
params.cleanup_work     = false
params.run_qc_only      = false

// ── Pathway enrichment (ORA on DESeq2 DEGs) ──
params.run_enrichment    = false
params.enrich_databases  = "GO_BP,KEGG,REACTOME,MSIGDB_H"
params.enrich_padj       = 0.05
params.enrich_qvalue     = 0.2

// ── BMD Quality Filters ──
params.bmdu_bmdl_ratio     = 40.0
params.bmd_max_dose_filter = true
params.bmd_extrap_factor   = 10.0
params.bmd_extrap_filter   = false   // flag only by default; true = also remove
params.pathway_min_coverage = 20.0   // coverage-gated tPOD threshold (%); does not affect the NTP 2018 tPOD
params.fold_change_min     = 0.0
params.use_msigdb          = true

// ── Aligner selection: "star" or "hisat2" ──
params.aligner          = "star"
params.hisat2_index     = "${HOME}/databases/hg38_reference_v50/hisat2_index/genome"
params.run_hisat2       = false
params.run_qualimap     = false
params.run_salmon_pseudo = false

// ── TempO-Seq targeted sequencing mode ──
params.platform         = "rnaseq"        // "rnaseq" or "temposeq"
params.temposeq_manifest = null            // BioSpyder manifest CSV
params.temposeq_star_overhang = 49         // readLength - 1
// Prebuilt probe STAR index — when set, BUILD_TEMPOSEQ_STAR_INDEX is skipped.
// The index is identical for any dataset sharing a manifest (e.g. all hWTv2 runs),
// so building it once and reusing it saves the build step and ~5.6 GB per run.
params.temposeq_star_index = null

// ── Local FASTQ input (skip download) ──
params.fastq_dir        = null
params.trimmed_dir      = null
params.tx2gene          = null   // auto-derived from GTF dir; override if needed

def direct_mode = (params.count_matrix != null)
def run_base = params.run_name ? "${params.outdir}/runs/${params.run_name}" : params.outdir
def use_star   = (params.aligner == "star")
def use_hisat2 = (params.aligner == "hisat2")
def is_temposeq = (params.platform == "temposeq")

log.info """
╔══════════════════════════════════════════════════════════╗
║         RNA-seq / TempO-Seq Analysis Pipeline           ║
╠══════════════════════════════════════════════════════════╣
║  Mode            : ${direct_mode ? '⚡ DIRECT ANALYSIS' : '🔬 FULL PIPELINE'}
║  Platform        : ${is_temposeq ? '🎯 TempO-Seq (targeted)' : '🧬 RNA-seq (whole transcriptome)'}
║  Aligner         : ${params.aligner.toUpperCase()}
║  Layout          : ${params.layout}
║  Metadata        : ${params.metadata}
║  Output          : ${params.outdir}
${params.run_name ? '║  Run name        : ' + params.run_name : ''}
${direct_mode ? '║  Count matrix    : ' + params.count_matrix : ''}
${params.fastq_dir ? '║  FASTQ source    : 📂 Local raw (' + params.fastq_dir + ')' : ''}
${params.trimmed_dir ? '║  FASTQ source    : 📂 Local trimmed (' + params.trimmed_dir + ')' : ''}
${!params.fastq_dir && !params.trimmed_dir && !direct_mode ? '║  FASTQ source    : 🌐 SRA Download' : ''}
╠══════════════════════════════════════════════════════════╣
║  Core strategy    : ${_totalCores} total cores
║    Download       : 1 core × 3 parallel (network-bound)
║    Fastp          : 1 core × ${Math.max(1, _totalCores - 1)} parallel
║    FastQ Screen   : 2 cores (independent)
║    ${params.aligner.toUpperCase().padRight(5)}         : ${Math.max(2, (int)(_totalCores / 2))} cores × 2 parallel${use_star ? ' (shared memory)' : ''}
║    Post-align QC  : 1 core × ${Math.max(1, _totalCores - 2)} parallel
║    Final steps    : ${_totalCores} cores
╠══════════════════════════════════════════════════════════╣
║  Steps enabled:
║   1.  Download SRA       : ${params.run_download}
║   2.  fastp (trim+QC)    : ${params.run_fastp}
║   3.  FastQ Screen       : ${params.run_fastq_screen}
║   4a. STAR alignment     : ${use_star}
║   4b. HISAT2 alignment   : ${use_hisat2}
║   5.  samtools stats     : ${params.run_samtools_stats}
║   6.  Strandedness       : ${params.run_strandedness}
║   7a. Coverage (HK)      : ${params.run_coverage_hk}
║   7b. Coverage (full)    : ${params.run_coverage_full}
║   8.  Read distribution  : ${params.run_read_distribution}
║   9a. Picard RNA metrics : ${params.run_picard}
║   9b. Qualimap           : ${params.run_qualimap}
║  10.  featureCounts      : ${params.run_featurecounts}
║  11a. Salmon (aligned)   : ${params.run_salmon}
║  11b. Salmon (pseudo)    : ${params.run_salmon_pseudo}
║  12.  Merge counts       : ${params.run_merge_counts}
║  13.  MultiQC            : ${params.run_multiqc}
║  14.  DESeq2             : ${params.run_deg}
║  15.  DRomics/BMD        : ${params.run_dromics}
║  16.  Pathway enrichment : ${params.run_enrichment}
╚══════════════════════════════════════════════════════════╝
"""

// ============================================================
//  PROCESSES
// ============================================================

// Locate a sample's local FASTQ file(s). Accepts <sid>_1/_R1/_R1_001 naming and
// .fastq.gz or .fq.gz; for pre-trimmed input, <sid>_trimmed_* is preferred.
// Keep in sync with _find_local_fastqs() in aracra_star_app.py.
def localFastqs(dir, sid, layout, trimmed) {
    def exts = ['.fastq.gz', '.fq.gz']
    def pre  = trimmed ? ['_trimmed', ''] : ['']
    def pick = { List tags ->
        for (p in pre) { for (t in tags) { for (e in exts) {
            def f = file("${dir}/${sid}${p}${t}${e}")
            if (f.exists()) return f
        } } }
        return null
    }
    if (layout == 'PE') {
        def r1 = pick(['_1', '_R1', '_R1_001'])
        def r2 = pick(['_2', '_R2', '_R2_001'])
        if (!r1 || !r2)
            error "Paired FASTQs for sample '${sid}' not found in ${dir} " +
                  "(expected ${sid}_1/_2 or _R1/_R2 with .fastq.gz or .fq.gz)"
        return [r1, r2]
    }
    def r = pick(['', '_1', '_R1', '_R1_001'])
    if (!r)
        error "FASTQ for sample '${sid}' not found in ${dir} " +
              "(expected ${sid}.fastq.gz / ${sid}_1.fastq.gz or .fq.gz)"
    return [r]
}

process PARSE_METADATA {
    label 'minimal'
    publishDir "${params.outdir}/metadata", mode: 'copy'

    input:  path metadata
    output:
    path "sample_ids.txt", emit: sample_ids
    path "metadata.csv",   emit: metadata_csv

    script:
    """
    #!/usr/bin/env python3
    import openpyxl, csv
    # the app saves uploaded .csv metadata (and pasted-accession stubs) as CSV
    if "${metadata}".lower().endswith(".csv"):
        with open("${metadata}", newline="", encoding="utf-8-sig") as fh:
            rows = [tuple(v if v != "" else None for v in r) for r in csv.reader(fh)]
    else:
        wb = openpyxl.load_workbook("${metadata}", read_only=True)
        ws = wb.active
        rows = list(ws.iter_rows(values_only=True))
    header = [str(h).strip() for h in rows[0]]
    sample_col = 0
    for i, h in enumerate(header):
        if 'sample' in h.lower() or 'srr' in h.lower():
            sample_col = i; break
    with open("sample_ids.txt","w") as fi, open("metadata.csv","w",newline="") as fc:
        w = csv.writer(fc); w.writerow(header)
        for row in rows[1:]:
            if row[sample_col] is not None:
                sid = str(row[sample_col]).strip()
                if sid:
                    fi.write(sid+"\\n")
                    w.writerow([str(v).strip() if v else "" for v in row])
    """
}

// ---- LIGHT: 1 core, many parallel ----

process DOWNLOAD_SRA {
    label 'download'
    tag "${sample_id}"
    publishDir "${params.outdir}/data", mode: 'symlink'
    errorStrategy { task.attempt <= 2 ? 'retry' : 'finish' }
    maxRetries 2

    input:  val sample_id
    output: tuple val(sample_id), path("${sample_id}*.fastq.gz"), emit: fastq

    script:
    def cores = Math.max(2, task.cpus)
    if (params.layout == "PE")
        """
        prefetch ${sample_id} --max-size 50G
        fasterq-dump --split-3 ${sample_id} --threads ${cores} --progress --temp . --mem ${task.memory.toMega()}M
        pigz -p ${cores} ${sample_id}_1.fastq ${sample_id}_2.fastq 2>/dev/null || \
            gzip ${sample_id}_1.fastq ${sample_id}_2.fastq
        rm -rf ${sample_id}/ ${sample_id}.fastq
        """
    else
        """
        prefetch ${sample_id} --max-size 50G
        fasterq-dump --split-3 ${sample_id} --threads ${cores} --progress --temp . --mem ${task.memory.toMega()}M
        [ -f ${sample_id}_1.fastq ] && [ ! -f ${sample_id}_2.fastq ] && \
            mv ${sample_id}_1.fastq ${sample_id}.fastq
        pigz -p ${cores} ${sample_id}.fastq 2>/dev/null || gzip ${sample_id}.fastq
        rm -rf ${sample_id}/
        """
}

process FASTP {
    label 'pre_qc'
    tag "${sample_id}"
    publishDir "${params.outdir}/qc/fastp", mode: 'copy', pattern: "*.{html,json}"
    // hard link, not copy: same data as the work dir without using the disk twice
    publishDir "${params.outdir}/trimmed", mode: 'link', pattern: "*_trimmed*"

    input:  tuple val(sample_id), path(reads)
    output:
    tuple val(sample_id), path("*_trimmed*.fastq.gz"), emit: trimmed_reads
    path("${sample_id}_fastp.html"),                    emit: html
    path("${sample_id}_fastp.json"),                    emit: json

    script:
    if (params.layout == "PE")
        """
        fastp -i ${reads[0]} -I ${reads[1]} \
            -o ${sample_id}_trimmed_1.fastq.gz -O ${sample_id}_trimmed_2.fastq.gz \
            --detect_adapter_for_pe \
            -h ${sample_id}_fastp.html -j ${sample_id}_fastp.json --thread ${task.cpus}
        """
    else
        """
        fastp -i ${reads[0]} -o ${sample_id}_trimmed.fastq.gz \
            -h ${sample_id}_fastp.html -j ${sample_id}_fastp.json --thread ${task.cpus}
        """
}

// ---- SCREEN: 2 cores, independent ----

process FASTQ_SCREEN {
    label 'screen'
    tag "${sample_id}"
    publishDir "${params.outdir}/qc/fastq_screen", mode: 'copy'

    input:  tuple val(sample_id), path(reads)
    output:
    path("*.txt"),  emit: report
    path("*.html"), emit: html
    path("*.png"),  optional: true, emit: png

    script:
    """
    fastq_screen --conf ${params.fastq_screen_conf} --aligner bowtie2 \
        --threads ${task.cpus} --outdir . ${reads[0]}
    """
}

// ---- HEAVY: All cores, 1 at a time ----

// ---- STAR: Load genome into shared memory (once, before all alignments) ----
process STAR_LOAD_GENOME {
    label 'final'

    output: val(true), emit: genome_loaded

    script:
    """
    STAR --genomeDir ${params.star_index} --genomeLoad Remove 2>/dev/null || true
    STAR --genomeDir ${params.star_index} --genomeLoad LoadAndExit
    """
}

// ---- STAR: Remove genome from shared memory (after all alignments) ----
process STAR_REMOVE_GENOME {
    label 'minimal'

    input: val(all_done)

    script:
    """
    STAR --genomeDir ${params.star_index} --genomeLoad Remove
    """
}

process STAR_ALIGN {
    label 'heavy'
    tag "${sample_id}"
    publishDir "${params.outdir}/star", mode: 'link'
    errorStrategy { task.attempt <= 1 ? 'retry' : 'finish' }
    maxRetries 1

    input:
    tuple val(sample_id), path(reads)
    val genome_ready

    output:
    tuple val(sample_id), path("${sample_id}_Aligned.sortedByCoord.out.bam"), emit: bam
    path("${sample_id}_Log.final.out"),        emit: log_final
    path("${sample_id}_Log.out"),              emit: log_out
    path("${sample_id}_ReadsPerGene.out.tab"), emit: reads_per_gene
    path("${sample_id}_SJ.out.tab"),           emit: splice_junctions

    script:
    def read_files = (params.layout == "PE") ? "${reads[0]} ${reads[1]}" : "${reads[0]}"
    def read_cmd   = reads[0].name.endsWith('.gz') ? "--readFilesCommand zcat" : ""
    """
    STAR --runThreadN ${task.cpus} \
        --genomeDir ${params.star_index} \
        --genomeLoad LoadAndKeep \
        --readFilesIn ${read_files} ${read_cmd} \
        --outFileNamePrefix ${sample_id}_ \
        --outSAMtype BAM SortedByCoordinate \
        --outSAMunmapped Within \
        --quantMode GeneCounts \
        --limitBAMsortRAM ${params.star_ram}

    # STAR exits 0 even when the BAM could not be written completely (e.g. disk
    # full) — fail here so the task is retried instead of breaking indexing later
    samtools quickcheck -v ${sample_id}_Aligned.sortedByCoord.out.bam || {
        echo "ERROR: truncated BAM for ${sample_id} — check free disk space" >&2; exit 1; }
    """
}

// ── NEW: Layer 1 alignment QC outlier check ──────────────────────────────────
process QC_OUTLIER_CHECK {
    label 'minimal'
    publishDir "${params.outdir}/qc/outlier", mode: 'copy'

    input:
    path alignment_logs
    val aligner_type

    output: path "outlier_flag.json", emit: outlier_flag

    script:
    """
    python3 ${projectDir}/scripts/qc_outlier_check.py \
        --star_dir . \
        --outdir   . \
        --aligner  ${aligner_type} \
        --min_unique_pct ${params.min_unique_pct} \
        --iqr_k    ${params.qc_iqr_k}
    """
}

// ── Layer 2: Expression QC check (PCA outlier detection — no DESeq2) ─────────
process QC_EXPRESSION_CHECK {
    label 'final'
    publishDir "${run_base}/qc_results", mode: 'copy'
    errorStrategy 'finish'

    input:
    path count_matrix
    path metadata

    output:
    path("pca_outlier_flag.json"), optional: true, emit: pca_flag
    path("qc_summary.json"),      optional: true, emit: qc_summary
    path("pca_qc_plot.png"),      optional: true, emit: pca_plot

    script:
    """
    Rscript ${projectDir}/scripts/run_qc_check.R \
        --counts    ${count_matrix} \
        --metadata  ${metadata} \
        --treatment "${params.treatment}" \
        --control   "${params.control}" \
        --outdir    . \
        --read_thresh ${params.read_threshold} \
        --gini_cutoff ${params.gini_cutoff} \
        --qc_iqr_k ${params.qc_iqr_k} \
        --qc_library_flags ${params.qc_library_flags} \
        --group_tree_height ${params.group_tree_height} \
        --ref_counts "${params.qc_ref_counts}" \
        --ref_metadata "${params.qc_ref_metadata}" \
        --mode      "deseq2"
    """
}

// ---- LIGHT: Post-alignment QC (1 core, many parallel) ----

// ---- HISAT2 Alignment (alternative to STAR, uses ~8 GB RAM) ----
process HISAT2_ALIGN {
    label 'heavy'
    tag "${sample_id}"
    publishDir "${params.outdir}/hisat2", mode: 'link'
    errorStrategy { task.attempt <= 1 ? 'retry' : 'finish' }
    maxRetries 1

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("${sample_id}_sorted.bam"), emit: bam
    path("${sample_id}_align_summary.txt"),                 emit: log_summary

    script:
    def read_input = (params.layout == "PE") ? "-1 ${reads[0]} -2 ${reads[1]}" : "-U ${reads[0]}"
    def sort_mb    = Math.max(200, (int)((task.memory.toMega() * 0.3) / task.cpus))
    """
    hisat2 -x ${params.hisat2_index} \
        ${read_input} \
        -p ${task.cpus} --dta --no-unal \
        --summary-file ${sample_id}_align_summary.txt \
    | samtools sort -@ ${task.cpus} -m ${sort_mb}M \
        -T ${sample_id}_tmp -o ${sample_id}_sorted.bam

    samtools quickcheck -v ${sample_id}_sorted.bam || {
        echo "ERROR: truncated BAM for ${sample_id} — check free disk space" >&2; exit 1; }
    """
}

process SAMTOOLS_INDEX {
    label 'post_align'
    tag "${sample_id}"
    publishDir "${params.outdir}/${params.aligner}", mode: 'link'

    input:  tuple val(sample_id), path(bam)
    output: tuple val(sample_id), path(bam), path("${bam}.bai"), emit: indexed_bam

    script:
    """
    samtools index ${bam}
    """
}

process SAMTOOLS_FLAGSTAT {
    label 'post_align'
    tag "${sample_id}"
    publishDir "${params.outdir}/qc/samtools", mode: 'copy'

    input:  tuple val(sample_id), path(bam), path(bai)
    output: path("${sample_id}_flagstat.txt"), emit: flagstat

    script:
    """
    samtools flagstat ${bam} > ${sample_id}_flagstat.txt
    """
}

process SAMTOOLS_IDXSTATS {
    label 'post_align'
    tag "${sample_id}"
    publishDir "${params.outdir}/qc/samtools", mode: 'copy'

    input:  tuple val(sample_id), path(bam), path(bai)
    output: path("${sample_id}_idxstats.txt"), emit: idxstats

    script:
    """
    samtools idxstats ${bam} > ${sample_id}_idxstats.txt
    """
}

process INFER_STRANDEDNESS {
    label 'post_align'
    tag "${sample_id}"
    publishDir "${params.outdir}/qc/strandedness", mode: 'copy'

    input:  tuple val(sample_id), path(bam), path(bai)
    output:
    tuple val(sample_id), path("${sample_id}_strandedness.txt"), emit: strand_report
    tuple val(sample_id), env(STRAND_FEATURECOUNTS),             emit: strand_fc
    tuple val(sample_id), env(STRAND_SALMON),                    emit: strand_salmon

    script:
    """
    infer_experiment.py -r ${params.housekeeping_bed} -i ${bam} > ${sample_id}_strandedness.txt

    # RSeQC labels: SE "++,--" / "+-,-+"; PE "1++,1--,2+-,2-+" / "1+-,1-+,2++,2--"
    FRAC_FORWARD=\$(grep -E '"(\\+\\+,--|1\\+\\+,1--,2\\+-,2-\\+)"' ${sample_id}_strandedness.txt | awk '{print \$NF}')
    FRAC_REVERSE=\$(grep -E '"(\\+-,-\\+|1\\+-,1-\\+,2\\+\\+,2--)"' ${sample_id}_strandedness.txt | awk '{print \$NF}')
    FRAC_FORWARD=\${FRAC_FORWARD:-0}
    FRAC_REVERSE=\${FRAC_REVERSE:-0}

    if (( \$(echo "\$FRAC_REVERSE > 0.75" | bc -l) )); then
        STRAND_FEATURECOUNTS="2"
        STRAND_SALMON="${params.layout == 'PE' ? 'ISR' : 'SR'}"
    elif (( \$(echo "\$FRAC_FORWARD > 0.75" | bc -l) )); then
        STRAND_FEATURECOUNTS="1"
        STRAND_SALMON="${params.layout == 'PE' ? 'ISF' : 'SF'}"
    else
        STRAND_FEATURECOUNTS="0"
        STRAND_SALMON="IU"
    fi

    echo "featureCounts_strand=\$STRAND_FEATURECOUNTS" >> ${sample_id}_strandedness.txt
    echo "salmon_libtype=\$STRAND_SALMON" >> ${sample_id}_strandedness.txt
    """
}

process GENEBODY_COVERAGE_HK {
    label 'post_align'
    tag "${sample_id}"
    publishDir "${params.outdir}/qc/genebody_coverage/housekeeping", mode: 'copy'

    input:  tuple val(sample_id), path(bam), path(bai)
    output: path("${sample_id}_hk_coverage*"), emit: coverage

    script:
    """
    geneBody_coverage.py -r ${params.housekeeping_bed} -i ${bam} -o ${sample_id}_hk_coverage
    """
}

process GENEBODY_COVERAGE_FULL {
    label 'post_align'
    tag "${sample_id}"
    publishDir "${params.outdir}/qc/genebody_coverage/full", mode: 'copy'

    input:  tuple val(sample_id), path(bam), path(bai)
    output: path("${sample_id}_full_coverage*"), emit: coverage

    script:
    """
    geneBody_coverage.py -r ${params.bed} -i ${bam} -o ${sample_id}_full_coverage
    """
}

process READ_DISTRIBUTION {
    label 'post_align'
    tag "${sample_id}"
    publishDir "${params.outdir}/qc/read_distribution", mode: 'copy'

    input:  tuple val(sample_id), path(bam), path(bai)
    output: path("${sample_id}_read_dist.txt"), emit: read_dist

    script:
    """
    read_distribution.py -r ${params.bed} -i ${bam} > ${sample_id}_read_dist.txt
    """
}

process PICARD_RNA_METRICS {
    label 'post_align'
    tag "${sample_id}"
    publishDir "${params.outdir}/qc/picard", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)
    val strand

    output:
    path("${sample_id}_rnaseq_metrics.txt"), emit: metrics
    path("${sample_id}_coverage.pdf"),       emit: coverage_pdf

    script:
    def ps = (strand == "2") ? "SECOND_READ_TRANSCRIPTION_STRAND" :
             (strand == "1") ? "FIRST_READ_TRANSCRIPTION_STRAND" : "NONE"
    """
    picard CollectRnaSeqMetrics I=${bam} O=${sample_id}_rnaseq_metrics.txt \
        REF_FLAT=${params.refflat} STRAND=${ps} CHART_OUTPUT=${sample_id}_coverage.pdf
    """
}

// ---- FINAL: All cores ----

process QUALIMAP_BAMQC {
    label 'post_align'
    tag "${sample_id}"
    publishDir "${params.outdir}/qc/qualimap/bamqc", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    path("${sample_id}_bamqc"), emit: bamqc_dir

    script:
    def mem = task.memory ? "--java-mem-size=${task.memory.toGiga()}G" : "--java-mem-size=4G"
    """
    unset DISPLAY
    qualimap bamqc -bam ${bam} -nt ${task.cpus} \
        -outdir ${sample_id}_bamqc -outformat HTML \
        ${mem}
    """
}

process QUALIMAP_RNASEQ {
    label 'post_align'
    tag "${sample_id}"
    publishDir "${params.outdir}/qc/qualimap/rnaseq", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)
    val strand

    output:
    path("${sample_id}_rnaseq"), emit: rnaseq_dir

    script:
    def mem      = task.memory ? "--java-mem-size=${task.memory.toGiga()}G" : "--java-mem-size=4G"
    def pe_flag  = (params.layout == "PE") ? "-pe" : ""
    def protocol = (strand == "2") ? "strand-specific-reverse" :
                   (strand == "1") ? "strand-specific-forward" : "non-strand-specific"
    """
    unset DISPLAY
    qualimap rnaseq -bam ${bam} -gtf ${params.gtf} \
        -outdir ${sample_id}_rnaseq -outformat HTML \
        -p ${protocol} ${pe_flag} \
        ${mem}
    """
}

process SALMON_PSEUDO {
    label 'final'
    tag "${sample_id}"
    publishDir "${params.outdir}/salmon_pseudo", mode: 'copy'

    input:
    tuple val(sample_id), path(reads)

    output:
    path("${sample_id}_quant"), emit: quant_dir

    script:
    def ri = (params.layout == "PE") ? "-1 ${reads[0]} -2 ${reads[1]}" : "-r ${reads[0]}"
    """
    salmon quant -i ${params.salmon_index} -l A ${ri} \
        -o ${sample_id}_quant --threads ${task.cpus} \
        --validateMappings --gcBias --seqBias
    """
}

process MERGE_SALMON_PSEUDO {
    label 'minimal'
    publishDir "${params.outdir}/counts", mode: 'copy'

    input:
    path quant_dirs

    output:
    path("salmon_pseudo_tpm_matrix.csv"),    emit: tpm_matrix
    path("salmon_pseudo_counts_matrix.csv"), emit: counts_matrix
    path("salmon_pseudo_gene_counts.csv"),   emit: gene_counts

    script:
    """
    #!/usr/bin/env python3
    import os, csv, glob, json

    qfiles  = sorted(glob.glob("*_quant/quant.sf"))
    samples = [os.path.basename(os.path.dirname(f)).replace("_quant","") for f in qfiles]

    tpm, cts = {}, {}
    for qf, s in zip(qfiles, samples):
        with open(qf) as fh:
            for row in csv.DictReader(fh, delimiter="\\t"):
                tx = row["Name"]
                if tx not in tpm: tpm[tx], cts[tx] = {}, {}
                tpm[tx][s] = row["TPM"]
                cts[tx][s] = row["NumReads"]

    for fname, data in [("salmon_pseudo_tpm_matrix.csv",tpm),("salmon_pseudo_counts_matrix.csv",cts)]:
        with open(fname,"w",newline="") as f:
            w = csv.writer(f); w.writerow(["transcript_id"]+samples)
            for tx in sorted(data): w.writerow([tx]+[data[tx].get(s,0) for s in samples])

    tx2gene_candidates = []
    explicit = "${params.tx2gene}"
    if explicit and explicit != "null":
        tx2gene_candidates.append(explicit)
    tx2gene_candidates.append(os.path.join(os.path.dirname("${params.gtf}"), "tx2gene.csv"))
    tx2gene_candidates.append(os.path.expanduser("~/databases/hg38_reference_v50/tx2gene.csv"))

    tx2gene = {}
    for path in tx2gene_candidates:
        if os.path.exists(path):
            with open(path) as f:
                r = csv.reader(f); next(r)
                for row in r:
                    if len(row) >= 2: tx2gene[row[0]] = row[1]
            break

    if tx2gene:
        gene_cts = {}
        for tx, sdict in cts.items():
            gene = tx2gene.get(tx.split("|")[0], tx.split(".")[0])
            if gene not in gene_cts: gene_cts[gene] = {s: 0.0 for s in samples}
            for s in samples:
                gene_cts[gene][s] = gene_cts[gene].get(s, 0.0) + float(sdict.get(s, 0))
        with open("salmon_pseudo_gene_counts.csv","w",newline="") as f:
            w = csv.writer(f); w.writerow(["gene_id"]+samples)
            for g in sorted(gene_cts): w.writerow([g]+[f"{gene_cts[g][s]:.0f}" for s in samples])
    else:
        import shutil
        print("WARNING: tx2gene.csv not found — using transcript-level counts as gene counts.")
        print("WARNING: DESeq2/DRomics results may be incorrect without gene-level aggregation.")
        print("WARNING: Run setup.sh to generate tx2gene.csv from GTF, or provide one manually.")
        shutil.copy("salmon_pseudo_counts_matrix.csv", "salmon_pseudo_gene_counts.csv")

    print(f"Salmon pseudo: {len(tpm)} transcripts x {len(samples)} samples")
    if tx2gene: print(f"Gene-level: {len(gene_cts)} genes")
    """
}

process FEATURECOUNTS {
    label 'final'
    publishDir "${params.outdir}/featurecounts", mode: 'copy'

    input:
    path bam_files
    path bai_files
    val strand

    output:
    path("gene_counts.txt"),         emit: counts
    path("gene_counts.txt.summary"), emit: summary

    script:
    def pe_flag = (params.layout == "PE") ? "-p --countReadPairs" : ""
    """
    featureCounts -a ${params.gtf} -o gene_counts.txt \
        -T ${task.cpus} -s ${strand} ${pe_flag} *.bam
    """
}

process SALMON_QUANT {
    label 'final'
    tag "${sample_id}"
    publishDir "${params.outdir}/salmon", mode: 'copy'

    input:
    tuple val(sample_id), path(reads)
    val libtype

    output: path("${sample_id}_quant"), emit: quant_dir

    script:
    def ri = (params.layout == "PE") ? "-1 ${reads[0]} -2 ${reads[1]}" : "-r ${reads[0]}"
    """
    salmon quant -i ${params.salmon_index} -l ${libtype} ${ri} \
        -o ${sample_id}_quant --threads ${task.cpus} --validateMappings
    """
}

process MAKE_COUNT_MATRIX {
    label 'minimal'
    publishDir "${params.outdir}/counts", mode: 'copy'

    input:
    path counts_file
    path metadata_csv

    output:
    path("gene_count_matrix.csv"), emit: count_matrix
    path("sample_metadata.csv"),   emit: sample_info

    script:
    """
    #!/usr/bin/env python3
    import csv, re, shutil
    with open("${counts_file}") as fh, open("gene_count_matrix.csv","w",newline="") as out:
        w = csv.writer(out)
        for line in fh:
            if line.startswith("#"): continue
            parts = line.strip().split("\\t")
            if parts[0] == "Geneid":
                samples = [re.sub(r'(_Aligned.*|_sorted\\.bam)\$','',c.split("/")[-1]) for c in parts[6:]]
                w.writerow(["gene_id"] + samples)
            else:
                w.writerow([parts[0]] + parts[6:])
    shutil.copy("${metadata_csv}","sample_metadata.csv")
    print(f"Count matrix: {len(samples)} samples")
    """
}

process MERGE_SALMON {
    label 'minimal'
    publishDir "${params.outdir}/counts", mode: 'copy'

    input:  path quant_dirs
    output:
    path("salmon_tpm_matrix.csv"),    emit: tpm_matrix
    path("salmon_counts_matrix.csv"), emit: counts_matrix

    script:
    """
    #!/usr/bin/env python3
    import os, csv, glob
    qfiles  = sorted(glob.glob("*_quant/quant.sf"))
    samples = [os.path.basename(os.path.dirname(f)).replace("_quant","") for f in qfiles]
    tpm, cts = {}, {}
    for qf, s in zip(qfiles, samples):
        with open(qf) as fh:
            for row in csv.DictReader(fh, delimiter="\\t"):
                tx = row["Name"]
                if tx not in tpm: tpm[tx], cts[tx] = {}, {}
                tpm[tx][s] = row["TPM"]; cts[tx][s] = row["NumReads"]
    for fname, data in [("salmon_tpm_matrix.csv",tpm),("salmon_counts_matrix.csv",cts)]:
        with open(fname,"w",newline="") as f:
            w = csv.writer(f); w.writerow(["transcript_id"]+samples)
            for tx in sorted(data): w.writerow([tx]+[data[tx].get(s,0) for s in samples])
    print(f"Salmon: {len(tpm)} transcripts x {len(samples)} samples")
    """
}

process MULTIQC {
    label 'minimal'
    publishDir "${params.outdir}/multiqc", mode: 'copy'

    input:  path('qc_files/*')
    output:
    path("multiqc_report.html"),  emit: report
    path("multiqc_report_data"),  emit: data

    script:
    """
    multiqc . --force -n multiqc_report.html -o .
    """
}

// ---- DESeq2 Analysis ----
process DESEQ2_ANALYSIS {
    label 'final'
    publishDir "${run_base}/deg_results", mode: 'copy'
    errorStrategy 'finish'

    input:
    path count_matrix
    path metadata

    output:
    path("*.csv"),  optional: true, emit: csvs
    path("*.png"),  optional: true, emit: plots
    path("*.json"), optional: true, emit: summary

    script:
    """
    Rscript ${projectDir}/scripts/run_deseq2.R \
        --counts      ${count_matrix} \
        --metadata    ${metadata} \
        --treatment   "${params.treatment}" \
        --control     "${params.control}" \
        --outdir      . \
        --fdr_strict  ${params.fdr_strict} \
        --fdr_relaxed ${params.fdr_relaxed} \
        --log2fc      ${params.log2fc_threshold} \
        --read_thresh ${params.read_threshold} \
        --gini_cutoff ${params.gini_cutoff} \
        --qc_iqr_k ${params.qc_iqr_k} \
        --qc_library_flags ${params.qc_library_flags} \
        --group_tree_height ${params.group_tree_height} \
        --ref_counts "${params.qc_ref_counts}" \
        --ref_metadata "${params.qc_ref_metadata}" \
        --exclude_samples "${params.exclude_samples}"
    """
}

// ---- Pathway Enrichment (ORA on DESeq2 DEGs) ----
// GO/KEGG/Reactome/MSigDB via clusterProfiler + ReactomePA + msigdbr — see
// scripts/run_enrichment.R for citations. Depends on DESEQ2_ANALYSIS output
// (Custom_Filtered_DEGs.csv, All_Results.csv), so it only makes sense chained
// after it, gated on params.run_deg as well as params.run_enrichment.
process ENRICHMENT_ANALYSIS {
    label 'final'
    publishDir "${run_base}/deg_results/enrichment", mode: 'copy'
    errorStrategy 'finish'

    input:
    path deg_csvs

    output:
    path("*.csv"),  optional: true, emit: csvs
    path("*.png"),  optional: true, emit: plots
    path("*.json"), optional: true, emit: summary

    script:
    """
    Rscript ${projectDir}/scripts/run_enrichment.R \
        --degs          Custom_Filtered_DEGs.csv \
        --all_results   All_Results.csv \
        --outdir        . \
        --databases     "${params.enrich_databases}" \
        --padj_cutoff   ${params.enrich_padj} \
        --qvalue_cutoff ${params.enrich_qvalue}
    """
}

// ---- DRomics / BMD Analysis ----
process DROMICS_ANALYSIS {
    label 'final'
    publishDir "${run_base}/dromics_results", mode: 'copy'
    errorStrategy 'finish'

    input:
    path count_matrix
    path metadata

    output:
    path("*.csv"),  optional: true, emit: csvs
    path("*.png"),  optional: true, emit: plots
    path("*.json"), optional: true, emit: summary

    script:
    """
    Rscript ${projectDir}/scripts/run_dromics.R \
        --counts    ${count_matrix} \
        --metadata  ${metadata} \
        --treatment "${params.treatment}" \
        --control   "${params.control}" \
        --outdir    . \
        --fdr       ${params.dr_fdr} \
        --criterion "${params.dr_criterion}" \
        --bmd       ${params.perform_bmd} \
        --bootstrap ${params.bmd_bootstrap} \
        --select_method "${params.dr_select_method}" \
        --transfo_method "${params.dr_transfo_method}" \
        --bmd_z     ${params.dr_bmd_z} \
        --bmd_x     ${params.dr_bmd_x} \
        --niter     ${params.dr_niter} \
        --exclude_samples "${params.exclude_samples}" \
        --bmdu_bmdl_ratio ${params.bmdu_bmdl_ratio} \
        --bmd_max_dose_filter ${params.bmd_max_dose_filter} \
        --bmd_extrap_factor ${params.bmd_extrap_factor} \
        --bmd_extrap_filter ${(params.bmd_extrap_filter == true || params.bmd_extrap_filter == "true") ? 'TRUE' : 'FALSE'} \
        --fold_change_min ${params.fold_change_min} \
        --read_thresh ${params.read_threshold} \
        --gini_cutoff ${params.gini_cutoff} \
        --qc_iqr_k ${params.qc_iqr_k} \
        --qc_library_flags ${params.qc_library_flags} \
        --group_tree_height ${params.group_tree_height} \
        --ref_counts "${params.qc_ref_counts}" \
        --ref_metadata "${params.qc_ref_metadata}" \
        --pathway_min_coverage ${params.pathway_min_coverage}
    """
}

// ============================================================
//  TEMPO-SEQ TARGETED ALIGNMENT PROCESSES
// ============================================================

process PARSE_TEMPOSEQ_MANIFEST {
    label 'minimal'
    publishDir "${params.outdir}/temposeq_ref", mode: 'copy'

    input:
    path manifest

    output:
    path "probes.fa",          emit: probes_fa
    path "probe_to_gene.tsv",  emit: probe_mapping

    script:
    """
    python3 ${projectDir}/scripts/parse_temposeq_manifest.py \
        --manifest ${manifest} \
        --outdir .
    """
}

process BUILD_TEMPOSEQ_STAR_INDEX {
    label 'heavy'
    publishDir "${params.outdir}/temposeq_ref", mode: 'copy'

    input:
    path probes_fa

    output:
    path "temposeq_star_index", emit: index_dir

    script:
    // Auto-calculate genomeSAindexNbases for small reference
    """
    GENOME_SIZE=\$(grep -v "^>" ${probes_fa} | tr -d '\\n' | wc -c)
    SA_NBASES=\$(python3 -c "import math; print(min(14, int(math.log2(\${GENOME_SIZE})/2 - 1)))")

    mkdir -p temposeq_star_index
    STAR --runMode genomeGenerate \\
        --genomeDir temposeq_star_index \\
        --genomeFastaFiles ${probes_fa} \\
        --genomeSAindexNbases \$SA_NBASES \\
        --runThreadN ${task.cpus}
    """
}

process TEMPOSEQ_STAR_ALIGN {
    tag "${sample_id}"
    label 'heavy'
    publishDir "${params.outdir}/temposeq_aligned", mode: 'copy',
        pattern: "*_{Log.final.out,Aligned.sortedByCoord.out.bam,idxstats.tsv}"

    input:
    tuple val(sample_id), path(reads)
    path index_dir

    output:
    tuple val(sample_id), path("${sample_id}_Aligned.sortedByCoord.out.bam"),
                          path("${sample_id}_Aligned.sortedByCoord.out.bam.bai"), emit: bam
    path "${sample_id}_idxstats.tsv",                                              emit: idxstats
    path "${sample_id}_Log.final.out",                                             emit: log_final

    script:
    def read_files = reads instanceof List ? reads.join(' ') : reads
    """
    STAR --runThreadN ${task.cpus} \\
        --genomeDir ${index_dir} \\
        --readFilesIn ${read_files} \\
        --readFilesCommand zcat \\
        --outSAMtype BAM SortedByCoordinate \\
        --outFileNamePrefix ${sample_id}_ \\
        --alignIntronMax 1 \\
        --outFilterMultimapNmax 1 \\
        --outFilterMismatchNmax 2 \\
        --outFilterMismatchNoverLmax 0.05 \\
        --outSAMattributes NH HI NM MD

    samtools index ${sample_id}_Aligned.sortedByCoord.out.bam
    samtools idxstats ${sample_id}_Aligned.sortedByCoord.out.bam > ${sample_id}_idxstats.tsv
    """
}

process TEMPOSEQ_AGGREGATE_COUNTS {
    label 'minimal'
    publishDir "${params.outdir}/counts", mode: 'copy'

    input:
    path probe_mapping
    path idxstats_files

    output:
    path "gene_counts.csv",              emit: counts
    path "temposeq_count_summary.json",  emit: summary

    script:
    """
    mkdir -p idxstats_dir
    cp ${idxstats_files} idxstats_dir/

    python3 ${projectDir}/scripts/temposeq_counts.py \\
        --mapping ${probe_mapping} \\
        --counts_dir idxstats_dir \\
        --outfile gene_counts.csv
    """
}

// ============================================================
//  WORKFLOW
// ============================================================
workflow {

    if (direct_mode) {
        // ══════════════════════════════════════════════════════════
        // DIRECT MODE: count matrix provided — QC check or analysis
        // ══════════════════════════════════════════════════════════

        count_ch    = Channel.fromPath(params.count_matrix)
        metadata_ch = Channel.fromPath(params.metadata)

        if (params.run_qc_only == true || params.run_qc_only == "true") {
            // QC-only mode: run PCA outlier detection, stop before analysis
            log.info "🔍 QC-only mode — running PCA outlier detection"
            QC_EXPRESSION_CHECK(count_ch, metadata_ch)
        } else {
            // Full analysis mode
            log.info "⚡ Direct analysis mode — running DESeq2/DRomics"
            if (params.run_deg == true || params.run_deg == "true") {
                DESEQ2_ANALYSIS(count_ch, metadata_ch)
                if (params.run_enrichment == true || params.run_enrichment == "true") {
                    ENRICHMENT_ANALYSIS(DESEQ2_ANALYSIS.out.csvs)
                }
            }
            if (params.run_dromics == true || params.run_dromics == "true") {
                DROMICS_ANALYSIS(
                    Channel.fromPath(params.count_matrix),
                    Channel.fromPath(params.metadata)
                )
            }
        }

    } else {
        // ══════════════════════════════════════════════════════════
        // FULL PIPELINE MODE
        // ══════════════════════════════════════════════════════════

        def need_alignment = (params.aligner != "none") &&
                              (params.run_featurecounts || params.run_salmon ||
                              params.run_samtools_stats || params.run_strandedness ||
                              params.run_coverage_hk || params.run_coverage_full ||
                              params.run_read_distribution || params.run_picard ||
                              params.run_qualimap == true || params.run_qualimap == "true")

        // 0. Parse metadata
        PARSE_METADATA(Channel.fromPath(params.metadata))
        sample_ids_ch = PARSE_METADATA.out.sample_ids.splitText().map{it.trim()}.filter{it.length()>0}

        // ── Get reads ──────────────────────────────────────────────────────────
        if (params.trimmed_dir) {
            log.info "📂 Using pre-trimmed FASTQs from: ${params.trimmed_dir}"
            reads_ch = sample_ids_ch.map { sid ->
                tuple(sid, localFastqs(params.trimmed_dir, sid, params.layout, true))
            }
        } else if (params.fastq_dir) {
            log.info "📂 Using local FASTQs from: ${params.fastq_dir}"
            raw_reads_ch = sample_ids_ch.map { sid ->
                tuple(sid, localFastqs(params.fastq_dir, sid, params.layout, false))
            }
            if (params.run_fastp) {
                FASTP(raw_reads_ch)
                reads_ch = FASTP.out.trimmed_reads
            } else {
                reads_ch = raw_reads_ch
            }
        } else {
            if (params.run_download) {
                DOWNLOAD_SRA(sample_ids_ch)
                raw_reads_ch = DOWNLOAD_SRA.out.fastq
            }
            if (params.run_fastp) {
                FASTP(raw_reads_ch)
                reads_ch = FASTP.out.trimmed_reads
            } else {
                reads_ch = raw_reads_ch
            }
        }

        // 3. FastQ Screen
        if (params.run_fastq_screen) {
            FASTQ_SCREEN(reads_ch)
        }

        // 4. Alignment + Counting
        if (need_alignment) {

            if (is_temposeq) {
                // ═══════════════════════════════════════════════════════
                // TEMPO-SEQ: Targeted probe-based alignment
                // ═══════════════════════════════════════════════════════
                log.info "🎯 TempO-Seq mode: aligning to probe reference (not whole genome)"

                manifest_ch = Channel.fromPath(params.temposeq_manifest)
                PARSE_TEMPOSEQ_MANIFEST(manifest_ch)

                // Reuse a prebuilt probe index when given one, else build it from the manifest
                if (params.temposeq_star_index) {
                    def _tsidx = file(params.temposeq_star_index)
                    if (!_tsidx.exists()) {
                        error "temposeq_star_index not found: ${params.temposeq_star_index}"
                    }
                    log.info "♻️  Reusing prebuilt probe STAR index: ${params.temposeq_star_index}"
                    temposeq_index_ch = Channel.value(_tsidx)
                } else {
                    BUILD_TEMPOSEQ_STAR_INDEX(PARSE_TEMPOSEQ_MANIFEST.out.probes_fa)
                    temposeq_index_ch = BUILD_TEMPOSEQ_STAR_INDEX.out.index_dir.first()
                }

                TEMPOSEQ_STAR_ALIGN(reads_ch, temposeq_index_ch)

                // Also create indexed_bam_ch for any QC steps that need it
                indexed_bam_ch = TEMPOSEQ_STAR_ALIGN.out.bam

                // Aggregate probe counts → gene-level matrix
                TEMPOSEQ_AGGREGATE_COUNTS(
                    PARSE_TEMPOSEQ_MANIFEST.out.probe_mapping,
                    TEMPOSEQ_STAR_ALIGN.out.idxstats.collect()
                )
                temposeq_counts_ch = TEMPOSEQ_AGGREGATE_COUNTS.out.counts

                // Alignment QC
                QC_OUTLIER_CHECK(TEMPOSEQ_STAR_ALIGN.out.log_final.collect(), "star")

            } else {
                // ═══════════════════════════════════════════════════════
                // RNA-SEQ: Whole transcriptome alignment
                // ═══════════════════════════════════════════════════════
                if (use_star) {
                    STAR_LOAD_GENOME()
                    STAR_ALIGN(reads_ch, STAR_LOAD_GENOME.out.genome_loaded)
                    SAMTOOLS_INDEX(STAR_ALIGN.out.bam)
                    indexed_bam_ch = SAMTOOLS_INDEX.out.indexed_bam
                    STAR_REMOVE_GENOME(STAR_ALIGN.out.bam.collect().map { true })
                    QC_OUTLIER_CHECK(STAR_ALIGN.out.log_final.collect(), "star")
                } else if (use_hisat2) {
                    HISAT2_ALIGN(reads_ch)
                    SAMTOOLS_INDEX(HISAT2_ALIGN.out.bam)
                    indexed_bam_ch = SAMTOOLS_INDEX.out.indexed_bam
                    QC_OUTLIER_CHECK(HISAT2_ALIGN.out.log_summary.collect(), "hisat2")
                }
            }

            // 5-9. Post-alignment QC (runs for both modes)
            if (params.run_samtools_stats) {
                SAMTOOLS_FLAGSTAT(indexed_bam_ch)
                SAMTOOLS_IDXSTATS(indexed_bam_ch)
            }

            // Defaults when strandedness inference is off (e.g. no BED): count
            // unstranded, let Salmon auto-detect the library type
            strand_fc_ch     = indexed_bam_ch.map { sid, bam, bai -> tuple(sid, "0") }
            strand_salmon_ch = indexed_bam_ch.map { sid, bam, bai -> tuple(sid, "A") }
            if (!is_temposeq && params.run_strandedness) {
                INFER_STRANDEDNESS(indexed_bam_ch)
                strand_fc_ch     = INFER_STRANDEDNESS.out.strand_fc
                strand_salmon_ch = INFER_STRANDEDNESS.out.strand_salmon
            }

            if (!is_temposeq) {
                if (params.run_coverage_hk)       { GENEBODY_COVERAGE_HK(indexed_bam_ch) }
                if (params.run_coverage_full)      { GENEBODY_COVERAGE_FULL(indexed_bam_ch) }
                if (params.run_read_distribution)  { READ_DISTRIBUTION(indexed_bam_ch) }

                if (params.run_picard) {
                    bam_strand_ch = indexed_bam_ch.join(strand_fc_ch)
                    PICARD_RNA_METRICS(
                        bam_strand_ch.map { sid, bam, bai, strand -> tuple(sid, bam, bai) },
                        bam_strand_ch.map { sid, bam, bai, strand -> strand }
                    )
                }

                if (params.run_qualimap == true || params.run_qualimap == "true") {
                    QUALIMAP_BAMQC(indexed_bam_ch)
                    if (params.run_strandedness) {
                        qm_strand_ch = indexed_bam_ch.join(strand_fc_ch)
                        QUALIMAP_RNASEQ(
                            qm_strand_ch.map { sid, bam, bai, strand -> tuple(sid, bam, bai) },
                            qm_strand_ch.map { sid, bam, bai, strand -> strand }
                        )
                    }
                }
            }

            // 10. featureCounts (RNA-seq only; TempO-Seq uses probe aggregation)
            if (!is_temposeq && params.run_featurecounts) {
                all_bams_ch = indexed_bam_ch.map { sid, bam, bai -> bam }.collect()
                all_bais_ch = indexed_bam_ch.map { sid, bam, bai -> bai }.collect()
                strand_val  = strand_fc_ch.map { sid, strand -> strand }.first()
                FEATURECOUNTS(all_bams_ch, all_bais_ch, strand_val)
            }

            // 11a. Salmon alignment-based (RNA-seq only)
            if (!is_temposeq && params.run_salmon) {
                salmon_in = reads_ch.join(strand_salmon_ch)
                SALMON_QUANT(
                    salmon_in.map { sid, reads, lib -> tuple(sid, reads) },
                    salmon_in.map { sid, reads, lib -> lib }
                )
            }
        } else {
            log.info "⏭ Skipping alignment — not needed for selected tools"
        }

        // 11b. Salmon pseudomapping
        if (params.run_salmon_pseudo == true || params.run_salmon_pseudo == "true") {
            SALMON_PSEUDO(reads_ch)
            MERGE_SALMON_PSEUDO(SALMON_PSEUDO.out.quant_dir.collect())
        }

        // 12. Count matrix
        if (params.run_merge_counts && params.run_featurecounts && need_alignment) {
            MAKE_COUNT_MATRIX(FEATURECOUNTS.out.counts, PARSE_METADATA.out.metadata_csv)
        }
        if (params.run_merge_counts && params.run_salmon && need_alignment) {
            MERGE_SALMON(SALMON_QUANT.out.quant_dir.collect())
        }

        // 13. MultiQC
        if (params.run_multiqc) {
            mqc_ch = Channel.empty()
            if (params.run_fastp && !params.trimmed_dir) { mqc_ch = mqc_ch.mix(FASTP.out.json) }
            if (params.run_fastq_screen)      { mqc_ch = mqc_ch.mix(FASTQ_SCREEN.out.report) }
            if (need_alignment) {
                if (is_temposeq) {
                    mqc_ch = mqc_ch.mix(TEMPOSEQ_STAR_ALIGN.out.log_final)
                } else {
                    if (use_star)                     { mqc_ch = mqc_ch.mix(STAR_ALIGN.out.log_final) }
                    if (use_hisat2)                   { mqc_ch = mqc_ch.mix(HISAT2_ALIGN.out.log_summary) }
                }
                if (params.run_samtools_stats)    { mqc_ch = mqc_ch.mix(SAMTOOLS_FLAGSTAT.out.flagstat)
                                                    mqc_ch = mqc_ch.mix(SAMTOOLS_IDXSTATS.out.idxstats) }
                if (params.run_strandedness)      { mqc_ch = mqc_ch.mix(INFER_STRANDEDNESS.out.strand_report.map{it[1]}) }
                if (params.run_coverage_hk)       { mqc_ch = mqc_ch.mix(GENEBODY_COVERAGE_HK.out.coverage) }
                if (params.run_coverage_full)     { mqc_ch = mqc_ch.mix(GENEBODY_COVERAGE_FULL.out.coverage) }
                if (params.run_read_distribution) { mqc_ch = mqc_ch.mix(READ_DISTRIBUTION.out.read_dist) }
                if (params.run_picard)            { mqc_ch = mqc_ch.mix(PICARD_RNA_METRICS.out.metrics) }
                if (params.run_qualimap == true || params.run_qualimap == "true") {
                    mqc_ch = mqc_ch.mix(QUALIMAP_BAMQC.out.bamqc_dir)
                    if (params.run_strandedness) { mqc_ch = mqc_ch.mix(QUALIMAP_RNASEQ.out.rnaseq_dir) }
                }
                if (params.run_featurecounts)     { mqc_ch = mqc_ch.mix(FEATURECOUNTS.out.summary) }
                if (params.run_salmon)            { mqc_ch = mqc_ch.mix(SALMON_QUANT.out.quant_dir) }
            }
            if (params.run_salmon_pseudo == true || params.run_salmon_pseudo == "true") {
                mqc_ch = mqc_ch.mix(SALMON_PSEUDO.out.quant_dir)
            }
            MULTIQC(mqc_ch.collect())
        }

        // 14-15. DESeq2 / DRomics
        // Determine which count matrix to use
        if (is_temposeq && need_alignment) {
            final_counts_ch = temposeq_counts_ch
        } else if (params.run_featurecounts && need_alignment) {
            final_counts_ch = FEATURECOUNTS.out.counts
        } else if (params.run_salmon_pseudo == true || params.run_salmon_pseudo == "true") {
            final_counts_ch = MERGE_SALMON_PSEUDO.out.gene_counts
        }

        if (params.run_deg == true || params.run_deg == "true") {
            DESEQ2_ANALYSIS(final_counts_ch, file(params.metadata))
            if (params.run_enrichment == true || params.run_enrichment == "true") {
                ENRICHMENT_ANALYSIS(DESEQ2_ANALYSIS.out.csvs)
            }
        }
        if (params.run_dromics == true || params.run_dromics == "true") {
            DROMICS_ANALYSIS(final_counts_ch, file(params.metadata))
        }
    }
}

workflow.onComplete {
    log.info """
    ╔══════════════════════════════════════════════════════════╗
    ║  Pipeline Complete!                                      ║
    ║  Status   : ${workflow.success ? '✅ SUCCESS' : '❌ FAILED'}
    ║  Duration : ${workflow.duration}
    ║  Output   : ${params.outdir}
    ╚══════════════════════════════════════════════════════════╝
    """

    if (workflow.success) {
        log.info "🧹 Cleaning up intermediate files..."

        def dataDir = new File("${params.outdir}/data")
        if (dataDir.exists()) {
            dataDir.eachFileMatch(~/.*\.fastq$/) { it.delete() }
        }

        def sraDir = new File("${System.getProperty('user.home')}/ncbi/sra")
        if (sraDir.exists()) { sraDir.deleteDir() }

        if (params.cleanup_work) {
            def workDir = new File(workflow.workDir.toString())
            if (workDir.exists()) {
                log.info "🧹 Removing work directory: ${workDir}"
                workDir.deleteDir()
            }
        } else {
            log.info "💡 Work directory preserved for -resume (set cleanup_work=true to remove)"
        }

        log.info "✅ Cleanup complete — trimmed reads, BAMs, and results preserved"
    }
}
