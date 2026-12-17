// Per-cell Alu editing index (AEI) with a reimplementation of RNAEditingIndexer (its read processing and summing;
// identical indices where the indexer's own strand call is unambiguous). The library orientation is forced from the pipeline's strandedness instead of the indexer's per-cell
// call, which fails or flips on low-coverage cells.
// No read-count filter here: every cell gets a row; the cut-off is chosen downstream (read-filter sweep).

// The indexer's read processing, per cell: reads in Alus, split by flag 16, trim 5 nt, mpileup, PileupToCount Q30.
process AEI_PILEUP {
    tag { "${meta.id}_c${chunk_id}" }
    label 'process_medium'
    conda params.aei_conda

    input:
    tuple val(meta), val(chunk_id), path(bams), path(bais), val(cell_names), val(strandedness)
    path alu_bed
    path genome_index

    output:
    tuple val(meta), val(chunk_id), path("cmp"), path("${meta.id}_c${chunk_id}.pileup_status.tsv"), val(strandedness), emit: chunk

    script:
    def bam_list  = bams instanceof List ? bams : [bams]
    def name_list = cell_names instanceof List ? cell_names : [cell_names]
    def pairs     = [bam_list.collect { it.name }, name_list].transpose().collect { it.join('\t') }.join('\n')
    def out       = "${meta.id}_c${chunk_id}"
    // Unstranded: one pileup of the whole BAM, as the indexer does; overlapping mates are only resolved within one pileup.
    def strand_sets = strandedness in ['forward', 'reverse'] ? '1 2' : 'all'
    """
    #!/bin/bash
    set -euo pipefail
    W=\$PWD
    export TMPDIR=\$W/tmp
    mkdir -p cmp work tmp
    # The indexer's samtools: mpileup >= 1.20 resolves overlapping-mate bases differently.
    SV=\$(samtools --version | head -n 1 | cut -d' ' -f2)
    [ "\$SV" = "${params.aei_samtools_version}" ] || { echo "samtools \$SV on PATH, AEI needs ${params.aei_samtools_version}" >&2; exit 1; }
    cat <<'PAIREOF' > _pairs.tsv
${pairs}
PAIREOF

    one() {
        local b=\$1 c=\$2 d=\$W/work/\$2
        mkdir -p \$d
        local n=\$(samtools view -c -F 0x904 -q 255 \$b) rc
        # Not inside an if condition: bash ignores set -e there, even in a subshell.
        (
            set -eo pipefail
            bedtools intersect -abam \$b -b ${alu_bed} -split | samtools sort -l 1 -T \$d/sort -o \$d/alu.bam -
            for s in ${strand_sets}; do
                case \$s in
                    1)   samtools view -b -f 16 -o \$d/s\$s.bam \$d/alu.bam ;;
                    2)   samtools view -b -F 16 -o \$d/s\$s.bam \$d/alu.bam ;;
                    all) mv \$d/alu.bam \$d/s\$s.bam ;;
                esac
                bam trimBam \$d/s\$s.bam \$d/s\$s.trim.bam 5 --noPhoneHome > /dev/null 2>&1
                samtools index \$d/s\$s.trim.bam
                samtools mpileup -B -d 1000000 \$d/s\$s.trim.bam -o \$d/s\$s.mpileup -l ${alu_bed} 2> /dev/null
                # PileupToCount exits 0 when it cannot read its input, so check its output exists.
                java -Xmx3g -jar ${params.aei_javautils_jar} PileupToCount -i \$d/s\$s.mpileup -o \$d/s\$s.cmpileup \\
                    -q ${params.qual} -f 33 -g \$(readlink -f ${genome_index}) > \$d/s\$s.ptc.log 2>&1
                [ -f \$d/s\$s.cmpileup ] || { echo "PileupToCount wrote no output: \$(tail -n 1 \$d/s\$s.ptc.log)"; exit 1; }
                gzip -c \$d/s\$s.cmpileup > \$W/cmp/\$c.s\$s.cmpileup.gz
            done
        ) > \$d.log 2>&1
        rc=\$?
        if [ \$rc -eq 0 ]; then
            printf '%s\\t%s\\tok\\t\\n' "\$c" "\$n"
            rm -rf \$d \$d.log
        else
            rm -f \$W/cmp/\$c.s*.cmpileup.gz
            mkdir -p \$W/fail_logs && cp \$d.log \$W/fail_logs/\$c.log
            for s in ${strand_sets}; do cp \$d/s\$s.ptc.log \$W/fail_logs/\$c.s\$s.ptc.log 2>/dev/null || true; done
            printf '%s\\t%s\\tfailed\\tread processing failed (exit %s): %s\\n' "\$c" "\$n" "\$rc" "\$(tail -n 1 \$d.log | tr '\\t' ' ')"
        fi
    }
    export -f one; export W
    xargs -P ${task.cpus} -L 1 bash -c 'one "\$0" "\$1"' < _pairs.tsv \\
        | (printf 'cell_barcode\\tn_uniq_reads\\tpileup_status\\tfail_reason\\n'; cat) > ${out}.pileup_status.tsv
    echo "${out}: \$(wc -l < _pairs.tsv) cells, strandedness ${strandedness}"
    awk -F'\\t' 'NR > 1 { n[\$3]++ } END { for (s in n) printf "  %s: %d\\n", s, n[s] }' ${out}.pileup_status.tsv
    rm -rf work tmp
    """
}

// Summing (bin/aei_own_sum.R) and the row of the sample's known orientation.
process AEI_SUM {
    tag { "${meta.id}_c${chunk_id}" }
    label 'process_low'

    input:
    tuple val(meta), val(chunk_id), path(cmp), path(pileup_status), val(strandedness)
    path snp_alleles
    path refseq_strand_bed
    path refseq_alu_strand

    output:
    tuple val(meta), path("${meta.id}_c${chunk_id}.aei.tsv.gz"), path("${meta.id}_c${chunk_id}.status.tsv"), emit: chunk

    script:
    def out      = "${meta.id}_c${chunk_id}"
    def stranded = strandedness in ['forward', 'reverse']
    // Stranded: bin/aei_own_sum.R, row of the known orientation. Unstranded:
    // bin/aei_own_unstranded_sum.R on the single pileup, row RefSeqThenMMSites
    // (the indexer's default output).
    def sum_cmd  = stranded ?
        "aei_own_sum.R \$c tmp/\$c.s1.cmpileup tmp/\$c.s2.cmpileup ${snp_alleles} sum/\$c.tsv ${refseq_strand_bed}" :
        "aei_own_unstranded_sum.R \$c tmp/\$c.sall.cmpileup tmp/\$c.none ${snp_alleles} ${refseq_alu_strand} sum/\$c.tsv"
    def sets     = stranded ? 's1 s2' : 'sall'
    def keep_row = stranded ? strandedness : 'RefSeqThenMMSites'
    """
    #!/bin/bash
    set -euo pipefail
    mkdir -p sum tmp
    export TMPDIR=\$PWD/tmp
    awk -F'\\t' 'NR > 1 && \$3 == "ok" { print \$1 }' ${pileup_status} > _ok.txt
    sum_one() {
        local c=\$1 s
        for s in ${sets}; do zcat ${cmp}/\$c.\$s.cmpileup.gz > tmp/\$c.\$s.cmpileup; done
        ${sum_cmd} > tmp/\$c.log 2>&1 || echo "\$c" >> _sum_failed.txt
        rm -f tmp/\$c.*.cmpileup
    }
    export -f sum_one
    touch _sum_failed.txt
    xargs -P ${task.cpus} -I{} bash -c 'sum_one {}' < _ok.txt

    first=\$(ls sum/*.tsv 2>/dev/null | head -n 1 || true)
    {
        if [ -n "\$first" ]; then head -n 1 \$first; fi
        for f in sum/*.tsv; do
            if [ -e "\$f" ]; then awk -F'\\t' 'NR > 1 && \$2 == "${keep_row}"' \$f; fi
        done
    } | gzip > ${out}.aei.tsv.gz

    awk -F'\\t' -v OFS='\\t' '
        FILENAME == ARGV[1] { bad[\$1] = 1; next }
        FNR == 1 { print \$0; next }
        \$3 == "ok" && (\$1 in bad) { \$3 = "failed"; \$4 = "summing failed" }
        { print }' _sum_failed.txt ${pileup_status} \\
        | sed '1s/pileup_status/aei_status/; 1s/fail_reason/aei_fail_reason/' > ${out}.status.tsv
    """
}

process AEI_MERGE {
    tag { "${meta.id}" }
    label 'process_low'
    publishDir { "${params.outdir}/${meta.id}/05_percell_aei" }, mode: 'copy'

    input:
    tuple val(meta), path(tsvs), path(statuses), path(annot), val(bam_type), val(strandedness)

    output:
    tuple val(meta), path("${meta.id}_percell_aei.tsv.gz"), emit: table

    script:
    """
    #!/usr/bin/env Rscript
    suppressPackageStartupMessages(library(data.table))
    # % A2G uses the first 6 of the 12 indices (one per complementary pair).
    six <- c("A2C", "A2G", "A2T", "C2A", "C2G", "C2T")
    idx <- c(six, "G2A", "G2C", "G2T", "T2A", "T2C", "T2G")
    # Stranded rows carry orientation + RefReads_* + RefSeq sense columns; unstranded rows carry the method only.
    keep <- c("orientation", "method", idx, paste0("RefReads_", c("A", "C", "G", "T")), "gene_sense_reads", "indexer_call")

    tsvs <- strsplit("${(tsvs instanceof List ? tsvs : [tsvs]).join(' ')}", " ")[[1]]
    aei <- rbindlist(lapply(tsvs, function(f) {
        d <- fread(cmd = paste("zcat", f), colClasses = list(character = "unit"))
        if (!nrow(d)) return(NULL)
        d[, c("unit", intersect(keep, names(d))), with = FALSE]
    }), fill = TRUE)
    if (!nrow(aei)) aei <- data.table(unit = character())
    setnames(aei, "unit", "cell_barcode")
    if (anyDuplicated(aei\$cell_barcode)) stop("duplicate cell rows in AEI output")

    st <- rbindlist(lapply(strsplit("${(statuses instanceof List ? statuses : [statuses]).join(' ')}", " ")[[1]],
                           fread, colClasses = list(character = c("cell_barcode", "aei_fail_reason"))))
    if (anyDuplicated(st\$cell_barcode)) stop("cell in more than one chunk")

    an <- fread("${annot}", header = FALSE, col.names = c("cell_barcode", "celltype"), select = 1:2, colClasses = "character")
    an <- an[!tolower(cell_barcode) %in% c("barcode", "cell_barcode", "cell", "cell_id")]
    an <- unique(an, by = "cell_barcode")

    dt <- merge(st, aei, by = "cell_barcode", all = TRUE)
    dt <- merge(an, dt, by = "cell_barcode", all = TRUE)
    dt[is.na(aei_status), `:=`(aei_status = "failed", aei_fail_reason = "no per-cell BAM (no reads in ${bam_type})")]
    if ("A2G" %in% names(dt)) {
        # 0/0: no read at reference A in any Alu. Not a failure.
        no_cov <- if ("RefReads_A" %in% names(dt)) dt[, is.na(A2G) & RefReads_A == 0] else dt[, rowSums(!is.na(.SD)) == 0, .SDcols = idx]
        dt[aei_status == "ok" & no_cov, `:=`(aei_status = "no_alu_coverage", aei_fail_reason = "no reads at Alu A positions")]
        dt[, pct_A2G := 100 * A2G / rowSums(.SD), .SDcols = six]
        dt[is.nan(pct_A2G), pct_A2G := NA_real_]
        # Signal check: A2G should be the top index and stand above the background of the other 11 types
        # (noisy platforms such as Drop-seq / Seq-Well / CEL-seq2 fail it).
        bg <- setdiff(idx, "A2G")
        dt[, a2g_top := A2G > do.call(pmax, .SD), .SDcols = bg]
        dt[, a2g_over_bg := A2G / apply(.SD, 1, median), .SDcols = bg]
        dt[!is.finite(a2g_over_bg), a2g_over_bg := NA_real_]
    } else dt[, `:=`(pct_A2G = NA_real_, a2g_top = NA, a2g_over_bg = NA_real_)]
    dt[, `:=`(sample = "${meta.id}", bam_type = "${bam_type}", strandedness = "${strandedness}",
              aei_engine = "aei_own (RNAEditingIndexer reimplementation)", snp_mask = "${file(params.aei_snp_alleles).name}")]
    setcolorder(dt, c("sample", "cell_barcode", "celltype", "aei_status", "aei_fail_reason", "n_uniq_reads",
                      "pct_A2G", "a2g_top", "a2g_over_bg", "bam_type", "strandedness"))
    fwrite(dt, "${meta.id}_percell_aei.tsv.gz", sep = "\\t", na = "NA")

    cat(sprintf("%s: %d cells (%d annotated), %d ok, %d not ok; median pct_A2G %.1f\\n", "${meta.id}", nrow(dt),
                sum(!is.na(dt\$celltype)), sum(dt\$aei_status == "ok"), sum(dt\$aei_status != "ok"),
                median(dt\$pct_A2G, na.rm = TRUE)))
    print(dt[aei_status != "ok", .N, by = .(aei_status, aei_fail_reason)])
    """
}
