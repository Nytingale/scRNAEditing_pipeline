// Per-cell Alu editing index (AEI) with RNAEditingIndexer.
// -rb is restricted per chunk to the Alu elements its cells cover: uncovered elements add nothing to any index,
// and the indexer's per-sample cost scales with the number of regions (pilot: 100 cells 31 min vs ~2.5 h).
// No read-count filter here: every cell gets a row; the cut-off is chosen downstream (read-filter sweep).

process AEI_CHUNK {
    tag { "${meta.id}_c${chunk_id}" }
    label 'process_medium'
    conda params.aei_conda

    input:
    tuple val(meta), val(chunk_id), path(bams), path(bais), val(cell_names), val(strandedness)
    path genome_fasta
    path alu_bed
    path refseq_bed
    path snps_bed
    path expression_bed

    output:
    tuple val(meta), path("${meta.id}_c${chunk_id}.EditingIndex.csv.gz"), path("${meta.id}_c${chunk_id}.status.tsv"), emit: chunk

    script:
    def bam_list  = bams instanceof List ? bams : [bams]
    def name_list = cell_names instanceof List ? cell_names : [cell_names]
    def pairs     = [bam_list.collect { it.name }, name_list].transpose().collect { it.join('\t') }.join('\n')
    def stranded  = strandedness in ['forward', 'reverse'] ? '--stranded' : ''
    def out       = "${meta.id}_c${chunk_id}"
    """
    #!/bin/bash
    set -euo pipefail
    W=\$PWD
    export TMPDIR=\$W/tmp
    mkdir -p in regions logs out cmp tmp

    # Input dir with absolute links named by cell: the indexer fails on relative paths.
    cat <<'PAIREOF' > _pairs.tsv
${pairs}
PAIREOF
    while IFS=\$'\\t' read -r b c; do
        ln -s "\$(readlink -f \$b)" "in/\$c.bam"
        ln -s "\$(readlink -f \$b.bai)" "in/\$c.bam.bai"
    done < _pairs.tsv

    while IFS=\$'\\t' read -r b c; do
        printf '%s\\t%s\\n' "\$c" "\$(samtools view -c -F 0x904 -q 255 in/\$c.bam)"
    done < _pairs.tsv > _n_uniq.tsv

    for b in in/*.bam; do bedtools bamtobed -split -i \$b | cut -f1-3; done \\
        | LC_ALL=C sort -k1,1 -k2,2n -T \$TMPDIR | bedtools merge -i - > _covered.bed
    bedtools intersect -u -a ${alu_bed} -b _covered.bed | bgzip > regions/alu_${out}.bed.gz
    N_REG=\$(zcat regions/alu_${out}.bed.gz | wc -l)
    echo "${out}: \$(wc -l < _pairs.tsv) cells, \$N_REG covered Alu elements, strandedness ${strandedness}"

    if [ "\$N_REG" -gt 0 ]; then
        # Its multiprocessing Manager puts a unix socket in TMPDIR (path limit ~107 chars, work dirs are longer).
        SOCK=\$(mktemp -d /tmp/aei_XXXXXX); trap 'rm -rf "\$SOCK"' EXIT
        TMPDIR=\$SOCK ${params.rnaeditingindexer_path} -d \$W/in -f .bam -l \$W/logs -os \$W/out -o \$W/cmp \\
            --genome UserProvided -gf \$(readlink -f ${genome_fasta}) -rb \$W/regions/alu_${out}.bed.gz \\
            --refseq \$(readlink -f ${refseq_bed}) --snps \$(readlink -f ${snps_bed}) \\
            --genes_expression \$(readlink -f ${expression_bed}) \\
            --q_threshold ${params.qual} ${stranded} --ts ${task.cpus} -mm AllMismatches --verbose \\
            > logs/indexer_stdout.txt 2>&1
    fi
    [ -s out/EditingIndex.csv ] || : > out/EditingIndex.csv
    gzip -c out/EditingIndex.csv > ${out}.EditingIndex.csv.gz

    # Status per cell: ok, or the indexer's error (e.g. "Strand Calling In Stranded Library is Ambiguous").
    cat logs/EditingIndex.*.log 2>/dev/null | awk '
        /Failed Processing of / { match(\$0, /Failed Processing of [^!]+/); cur = substr(\$0, RSTART + 21, RLENGTH - 21); next }
        cur != "" && /^[A-Za-z]+(Error|Exception): / { reason[cur] = \$0; cur = ""; next }
        /Failed To Run On / { match(\$0, /in\\/[^ !]+\\.bam/); c = substr(\$0, RSTART + 3, RLENGTH - 7); if (!(c in reason)) reason[c] = "indexer pipeline step failed" }
        END { for (c in reason) print c "\\t" reason[c] }' > _fail.tsv
    awk -F, 'NR > 1 { for (i = 1; i <= NF; i++) if (h[i] == "Sample") print \$i; next } { for (i = 1; i <= NF; i++) h[i] = \$i }' \\
        out/EditingIndex.csv > _ok.txt
    awk -F'\\t' -v OFS='\\t' -v nreg="\$N_REG" '
        FILENAME == ARGV[1] { ok[\$1] = 1; next }
        FILENAME == ARGV[2] { fail[\$1] = \$2; next }
        {
            st = (\$1 in ok) ? "ok" : "failed"
            why = (\$1 in ok) ? "" : (\$1 in fail) ? fail[\$1] : (nreg == 0 ? "no Alu coverage in chunk" : "no indexer output")
            print \$1, \$2, st, why, nreg
        }' _ok.txt _fail.tsv _n_uniq.tsv \\
        | (printf 'cell_barcode\\tn_uniq_reads\\taei_status\\taei_fail_reason\\tchunk_alu_regions\\n'; cat) > ${out}.status.tsv

    awk -F'\\t' 'NR > 1 { n[\$3]++ } END { for (s in n) printf "  %s: %d\\n", s, n[s] }' ${out}.status.tsv
    rm -rf cmp tmp
    """
}

process AEI_MERGE {
    tag { "${meta.id}" }
    label 'process_low'
    publishDir { "${params.outdir}/${meta.id}/05_percell_aei" }, mode: 'copy'

    input:
    tuple val(meta), path(csvs), path(statuses), path(annot), val(bam_type), val(strandedness)

    output:
    tuple val(meta), path("${meta.id}_percell_aei.tsv.gz"), emit: table

    script:
    """
    #!/usr/bin/env Rscript
    suppressPackageStartupMessages(library(data.table))
    # % A2G uses the first 6 of the 12 indices (one per complementary pair).
    six  <- c("A2C", "A2G", "A2T", "C2A", "C2G", "C2T")
    idx  <- paste0(c(six, "G2A", "G2C", "G2T", "T2A", "T2C", "T2G"), "EditingIndex")
    keep <- c("StrandDecidingMethod", idx, "IndexedCanonicalOfA2G", "IndexedMismatchesOfA2G",
              "NumOfAPositionsCovered", "TotalCoverageAtAPositions")

    csvs <- strsplit("${(csvs instanceof List ? csvs : [csvs]).join(' ')}", " ")[[1]]
    aei  <- rbindlist(lapply(csvs, function(f) {
        if (file.size(f) <= 30) return(NULL)
        d <- fread(cmd = paste("zcat", f), check.names = FALSE)
        if (!nrow(d)) return(NULL)
        d[, c("Sample", keep), with = FALSE]
    }), fill = TRUE)
    if (!nrow(aei)) aei <- data.table(Sample = character())
    setnames(aei, "Sample", "cell_barcode")
    if (anyDuplicated(aei\$cell_barcode)) stop("duplicate cell rows in indexer output")

    st <- rbindlist(lapply(strsplit("${(statuses instanceof List ? statuses : [statuses]).join(' ')}", " ")[[1]],
                           fread, colClasses = list(character = c("cell_barcode", "aei_fail_reason"))))
    if (anyDuplicated(st\$cell_barcode)) stop("cell in more than one chunk")

    an <- fread("${annot}", header = FALSE, col.names = c("cell_barcode", "celltype"), select = 1:2)
    an <- an[!tolower(cell_barcode) %in% c("barcode", "cell_barcode", "cell", "cell_id")]
    an <- unique(an, by = "cell_barcode")

    dt <- merge(st, aei, by = "cell_barcode", all = TRUE)
    dt <- merge(an, dt, by = "cell_barcode", all = TRUE)
    dt[is.na(aei_status), `:=`(aei_status = "failed", aei_fail_reason = "no per-cell BAM (no reads in ${bam_type})")]
    if (all(idx %in% names(dt))) {
        dt[, pct_A2G := 100 * A2GEditingIndex / rowSums(.SD), .SDcols = paste0(six, "EditingIndex")]
    } else dt[, pct_A2G := NA_real_]
    dt[, `:=`(sample = "${meta.id}", bam_type = "${bam_type}", strandedness = "${strandedness}")]
    setcolorder(dt, c("sample", "cell_barcode", "celltype", "aei_status", "aei_fail_reason", "n_uniq_reads",
                      "pct_A2G", "bam_type", "strandedness"))
    fwrite(dt, "${meta.id}_percell_aei.tsv.gz", sep = "\\t", na = "NA")

    cat(sprintf("%s: %d cells (%d annotated), %d ok, %d failed; median pct_A2G %.1f\\n", "${meta.id}", nrow(dt),
                sum(!is.na(dt\$celltype)), sum(dt\$aei_status == "ok"), sum(dt\$aei_status != "ok"),
                median(dt\$pct_A2G, na.rm = TRUE)))
    print(dt[aei_status != "ok", .N, by = aei_fail_reason])
    """
}
