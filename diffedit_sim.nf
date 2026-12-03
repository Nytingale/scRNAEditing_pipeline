#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
 * diffedit_sim.nf: plasmode simulation of differential-editing tests at predefined candidate sites.
 *
 * Units are real donor x cell-type pseudobulks (--units), or pseudo-replicates made by splitting each donor's cells
 * of a cell type into K random subsets (--pseudorep_input, for datasets with too few donors). Each design draws 2n
 * units without replacement, splits them into groups A and B in pairs from the same stratum, and plants known
 * differences at a fraction pi1 of the sites by binomial thinning of group B reads (bin/diffedit_designs.R). With
 * --spike_mode read (default) the planted changes are made in the reads and re-counted with the pipeline pileup;
 * with --spike_mode count they are made on the counts. Every design is tested by the production scripts in
 * diff_editing/scripts (REDIT-LLR, Wilcoxon, limma) and by pooled Fisher as a secondary comparator. In read mode
 * JACUSA2 call-2 also runs on the same spiked reads, one BAM per replicate, and calls a site at score >=
 * --jacusa_score (no p value). Combining is a second stage, run with -resume once the individual methods have been
 * evaluated: --combine names the methods that performed well enough (two or more of redit, wilcoxon, limma); TEST
 * then adds the production CCT + BH over them (plus capped CCT and the Bonferroni minimum) and EVALUATE adds their
 * union and intersection.
 *
 *   nextflow run diffedit_sim.nf -profile slurm,conda -c conf/slurm.config --units units.csv --sites sites.tsv \
 *       --genome_fasta genome.fa --outdir results_diffedit/<dataset> --label <dataset>
 *
 * --units           CSV: unit,donor,stratum,celltype,bam[,libtype]   (one BAM per donor x cell type)
 * --pseudorep_input CSV: donor,stratum,bam,barcodes[,libtype,prefix] (barcodes: barcode <tab> cell-type label;
 *                   CB tags in the BAM must match the barcodes after a trailing "-1" is removed)
 * --sites           TSV with header columns chr, pos (1-based), ref (A or T; other rows are ignored)
 */

params.units               = null
params.pseudorep_input     = null
params.sites               = null
params.genome_fasta        = null
params.outdir              = null
params.label               = 'diffedit'
params.celltypes           = null      // comma-separated subset of cell types (null = all)
params.n                   = '3,4,5'   // units per group
params.pi1                 = '0,0.1,0.3'
params.delta               = '0.05,0.1,0.2,0.3'
params.simulations         = 100       // designs per cell type x n x pi1
params.sites_per_design    = 1000
params.min_cov             = 10
params.min_samples         = 2
params.seed                = 8787
params.spike_mode          = 'read'    // read or count
params.shard_size          = 25        // designs per SPIKE_PILEUP / TEST task
params.q                   = '0.05,0.1'
params.alpha               = '0.05,0.01'
params.qual                = 30        // pileup base and mapping quality (as REQUANT_PILEUP)
params.combine             = null      // stage 2: methods to combine, e.g. 'redit,limma' (null = individual methods only)
params.jacusa              = true      // JACUSA2 call-2 on the spiked BAMs (read mode only)
params.jacusa_score        = 3         // call rule of the original manuscript
params.jacusa_min_cov      = 10        // call-2 -c
params.pseudorep_k         = 5
params.pseudorep_min_cells = 50        // per pseudo-replicate
params.de_scripts          = "${projectDir}/analysis/diff_editing/scripts"

def libtypeOf(r) {
    def lt = (r.libtype ?: 'forward').trim()
    if (!(lt in ['forward', 'reverse', 'unstranded'])) error("bad libtype '${lt}' (forward, reverse or unstranded)")
    return lt
}

// a single staged file arrives as a Path, whose join() would split it into path components
def csvOf(x) {
    return [x].flatten().join(',')
}

process MAKE_PSEUDOREPS {
    tag { donor }
    label 'process_medium'
    publishDir "${params.outdir}/pseudoreps", mode: 'copy', pattern: '*.tsv'

    input:
    tuple val(donor), val(stratum), path(bam), path(bai), path(barcodes), val(libtype), val(prefix)

    output:
    tuple val(donor), val(stratum), val(libtype), path("${donor}__*.bam"), path("${donor}__*.bam.bai"), emit: bams
    path "${donor}_pseudorep_summary.tsv", emit: summary
    path "${donor}_pseudorep_labels.tsv", emit: labels

    script:
    """
    set -euo pipefail
    Rscript ${projectDir}/bin/diffedit_pseudoreps.R --barcodes ${barcodes} --donor ${donor} \\
        --k ${params.pseudorep_k} --min_cells ${params.pseudorep_min_cells} --seed ${params.seed} \\
        --prefix '${prefix}' --out ${donor}_pseudorep_labels.tsv --summary ${donor}_pseudorep_summary.tsv
    mkdir -p split
    sinto filterbarcodes -b ${bam} -c ${donor}_pseudorep_labels.tsv -p ${task.cpus} --outdir split
    for f in split/*.bam; do
        g=\$(basename "\$f" .bam)
        samtools sort -@ ${task.cpus} -o "${donor}__\${g}.bam" "\$f"
        samtools index "${donor}__\${g}.bam"
    done
    """
}

process INDEX_BAM {
    tag { meta.unit }
    label 'process_low'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path(bam), path("${bam}.bai")

    script:
    "samtools index ${bam}"
}

process SITES_BED {
    label 'process_low'
    publishDir "${params.outdir}/prepare", mode: 'copy'

    input:
    path sites

    output:
    path 'candidate_sites.bed'

    script:
    """
    zcat -f ${sites} | awk -F'\\t' 'NR == 1 { for (i = 1; i <= NF; i++) h[\$i] = i
                                    if (!("chr" in h) || !("pos" in h) || !("ref" in h)) { print "sites need chr, pos, ref columns" > "/dev/stderr"; exit 1 }
                                    next }
        \$h["ref"] == "A" || \$h["ref"] == "T" { print \$h["chr"] "\\t" \$h["pos"] - 1 "\\t" \$h["pos"] }' \\
      | sort -k1,1 -k2,2n -u > candidate_sites.bed
    test -s candidate_sites.bed
    """
}

process QUANTIFY {
    tag { meta.unit }
    label 'process_low'

    input:
    tuple val(meta), path(bam), path(bai)
    path bed
    path fasta
    path fai

    output:
    path "${meta.unit}.counts.tsv"

    script:
    """
    set -euo pipefail
    samtools mpileup -B -q ${params.qual} -Q ${params.qual} -d 1000000 -l ${bed} -f ${fasta} ${bam} 2>/dev/null \\
      | perl ${projectDir}/bin/parse_pileup_stranded.pl ${meta.libtype} > ${meta.unit}.counts.tsv
    """
}

process PREPARE {
    label 'process_medium'
    publishDir "${params.outdir}/prepare", mode: 'copy'

    input:
    path units_csv
    path counts, stageAs: 'counts/*'

    output:
    path 'empirical_counts.tsv.gz', emit: empirical
    path 'site_strata.tsv', emit: strata
    path 'unit_summary.tsv', emit: summary

    script:
    """
    Rscript ${projectDir}/bin/diffedit_prepare.R --units ${units_csv} --counts counts \\
        --min_cov ${params.min_cov} --min_samples ${params.min_samples} \\
        --out empirical_counts.tsv.gz --sites_out site_strata.tsv --units_out unit_summary.tsv
    """
}

process DESIGNS {
    tag { ct }
    label 'process_medium'
    publishDir { "${params.outdir}/designs/${ct}" }, mode: 'copy', pattern: '*.tsv'

    input:
    val ct
    path empirical
    path strata

    output:
    tuple val(ct), path('designs.tsv'), path('truth.tsv'), path('assignment.tsv'), emit: tables
    tuple val(ct), path('shards/*.ids'), emit: shards, optional: true
    tuple val(ct), path('counts.tsv.gz'), emit: counts, optional: true
    path 'skipped.tsv', emit: skipped

    script:
    """
    set -euo pipefail
    Rscript ${projectDir}/bin/diffedit_designs.R --empirical ${empirical} --strata ${strata} --celltype '${ct}' \\
        --n ${params.n} --pi1 ${params.pi1} --delta ${params.delta} --simulations ${params.simulations} \\
        --sites ${params.sites_per_design} --min_cov ${params.min_cov} --min_samples ${params.min_samples} \\
        --seed ${params.seed} --mode ${params.spike_mode} --outdir .
    mkdir -p shards
    awk -F'\\t' 'NR > 1 { print \$1 }' designs.tsv | split -l ${params.shard_size} -d -a 4 --additional-suffix=.ids - shards/shard_
    """
}

process SPIKE_PILEUP {
    tag { "${ct}:${ids.baseName}" }
    label 'process_low'
    publishDir { "${params.outdir}/spike/${ct}" }, mode: 'copy', pattern: '*_{log,check}.tsv'

    input:
    tuple val(ct), path(ids), path(designs), path(truth), path(assignment), val(unit_ids),
          path(bams, stageAs: 'bam?/*'), path(bais, stageAs: 'bam?/*')
    path empirical
    path units_csv
    path fasta
    path fai

    output:
    tuple val(ct), path(ids), path("${ids.baseName}.counts.tsv.gz"), emit: counts
    path "${ids.baseName}_spike_log.tsv", emit: log
    path "${ids.baseName}_spike_check.tsv", emit: check

    script:
    def links = [unit_ids, bams, bais].transpose().collect { u, b, i ->
        "ln -sf \$(readlink -f ${b}) '${u}.bam'; ln -sf \$(readlink -f ${i}) '${u}.bam.bai'"
    }.join('\n    ')
    """
    set -euo pipefail
    ${links}
    bash ${projectDir}/bin/diffedit_spike_shard.sh ${ids} ${truth} ${assignment} ${designs} ${units_csv} \\
        ${fasta} ${projectDir}/bin ${params.qual}
    mv spike_log.tsv ${ids.baseName}_spike_log.tsv
    Rscript ${projectDir}/bin/diffedit_assemble.R --empirical ${empirical} --celltype '${ct}' --ids ${ids} \\
        --truth ${truth} --assignment ${assignment} --spiked spiked_counts.tsv \\
        --out ${ids.baseName}.counts.tsv.gz --check ${ids.baseName}_spike_check.tsv
    """
}

process JACUSA2_CALL2 {
    tag { "${ct}:${ids.baseName}" }
    label 'process_medium'

    input:
    tuple val(ct), path(ids), path(designs), path(truth), path(assignment), val(unit_ids),
          path(bams, stageAs: 'bam?/*'), path(bais, stageAs: 'bam?/*')
    path units_csv
    path fasta
    path fai

    output:
    path "${ids.baseName}.jacusa2.tsv.gz", emit: scores
    path "${ids.baseName}.jacusa2_runtime.tsv", emit: runtime

    script:
    def links = [unit_ids, bams, bais].transpose().collect { u, b, i ->
        "ln -sf \$(readlink -f ${b}) '${u}.bam'; ln -sf \$(readlink -f ${i}) '${u}.bam.bai'"
    }.join('\n    ')
    def jmem = Math.max(512, (task.memory.toMega() * 3).intdiv(4))
    """
    set -euo pipefail
    ${links}
    bash ${projectDir}/bin/diffedit_jacusa_shard.sh ${ids} ${truth} ${assignment} ${designs} ${units_csv} \\
        ${fasta} ${projectDir}/bin ${params.qual} ${params.jacusa_min_cov} ${task.cpus} ${jmem} \\
        ${ids.baseName}.jacusa2.tsv ${ids.baseName}.jacusa2_runtime.tsv
    gzip ${ids.baseName}.jacusa2.tsv
    """
}

process TEST {
    tag { "${ct}:${ids.baseName}" }
    label 'process_medium'

    input:
    tuple val(ct), path(ids), path(counts)

    output:
    path "${ids.baseName}.pvalues.tsv.gz", emit: pvalues
    path "${ids.baseName}.runtime.tsv", emit: runtime

    script:
    """
    Rscript ${projectDir}/bin/diffedit_test.R --counts ${counts} --ids ${ids} --de_scripts ${params.de_scripts} \\
        --min_cov ${params.min_cov} --min_samples ${params.min_samples} --ncores ${task.cpus} \\
        --out ${ids.baseName}.pvalues.tsv.gz --runtime ${ids.baseName}.runtime.tsv ${params.combine ? "--combine ${params.combine}" : ''}
    """
}

process EVALUATE {
    label 'process_medium'
    publishDir "${params.outdir}/evaluate", mode: 'copy'

    input:
    path pvalues, stageAs: 'pv?/*'
    path truth, stageAs: 'tr?/*'
    path designs, stageAs: 'ds?/*'
    path runtime, stageAs: 'rt?/*'
    path jacusa, stageAs: 'jc?/*'

    output:
    path '*.tsv'

    script:
    def jc = jacusa ? "--jacusa ${csvOf(jacusa)} --jacusa_score ${params.jacusa_score}" : ''
    """
    Rscript ${projectDir}/bin/diffedit_evaluate.R --pvalues ${csvOf(pvalues)} --truth ${csvOf(truth)} \\
        --designs ${csvOf(designs)} --runtime ${csvOf(runtime)} --q ${params.q} --alpha ${params.alpha} ${jc} \\
        ${params.combine ? "--combine ${params.combine}" : ''} --outdir .
    """
}

process PLOT {
    label 'process_low'
    publishDir "${params.outdir}/plots", mode: 'copy'

    input:
    path evaluated, stageAs: 'evaluate/*'

    output:
    path '*.{pdf,tsv}'

    script:
    """
    Rscript ${projectDir}/bin/diffedit_plot.R --evaldir evaluate --outdir . --q ${params.q.tokenize(',')[0]} --label '${params.label}'
    """
}

process MANIFEST {
    label 'process_low'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path inputs, stageAs: 'inputs/*'
    path plots

    output:
    path 'run_manifest.tsv'

    script:
    def p = params.findAll { k, v -> !(k in ['help']) }.collect { k, v -> "param\t${k}\t${v}" }.join('\n')
    """
    {
      printf 'field\\tkey\\tvalue\\n'
      printf 'run\\tworkflow\\tdiffedit_sim.nf\\n'
      printf 'run\\tsession\\t${workflow.sessionId}\\n'
      printf 'run\\tstarted\\t${workflow.start}\\n'
      printf 'run\\tproject_commit\\t%s\\n' "\$(git -C ${projectDir} rev-parse HEAD 2>/dev/null || echo NA)"
      printf 'run\\tnextflow\\t${nextflow.version}\\n'
      cat <<'EOP'
run\tcommand\t${workflow.commandLine}
${p}
EOP
      for f in inputs/*; do printf 'md5\\t%s\\t%s\\n' "\$(basename \$f)" "\$(md5sum < \$f | cut -d' ' -f1)"; done
      for f in ${params.de_scripts}/differential_editing_{redit,wilcoxon,limma,cct}.R ${params.de_scripts}/REDIT_LLR.R \\
               ${projectDir}/bin/diffedit_*; do
        printf 'md5\\t%s\\t%s\\n' "\$(basename \$f)" "\$(md5sum < \$f | cut -d' ' -f1)"
      done
      printf 'version\\tR\\t%s\\n' "\$(Rscript -e 'cat(R.version.string)')"
      for pk in data.table limma ggplot2; do printf 'version\\t%s\\t%s\\n' \$pk "\$(Rscript -e "cat(as.character(packageVersion('\$pk')))")"; done
      printf 'version\\tsamtools\\t%s\\n' "\$(samtools --version | head -1)"
      printf 'version\\tpysam\\t%s\\n' "\$(python3 -c 'import pysam; print(pysam.__version__)')"
      printf 'version\\tsinto\\t%s\\n' "\$(sinto --version 2>/dev/null || echo NA)"
      printf 'version\\tjacusa2\\t%s\\n' "\$(basename \$(ls \${CONDA_PREFIX}/share/jacusa2-*/JACUSA_v*.jar 2>/dev/null | head -n1) 2>/dev/null || echo NA)"
    } > run_manifest.tsv
    """
}

workflow {
    if (!params.outdir) error("--outdir is required")
    if (!params.sites || !params.genome_fasta) error("--sites and --genome_fasta are required")
    if ((params.units ? 1 : 0) + (params.pseudorep_input ? 1 : 0) != 1) error("give exactly one of --units or --pseudorep_input")
    if (!(params.spike_mode in ['read', 'count'])) error("--spike_mode must be read or count")

    def fasta = file(params.genome_fasta, checkIfExists: true)
    def fai   = file("${params.genome_fasta}.fai", checkIfExists: true)
    def keep  = params.celltypes ? params.celltypes.tokenize(',').collect { s -> s.trim() } : null

    def units = null
    if (params.pseudorep_input) {
        def pr_in = channel.fromPath(params.pseudorep_input, checkIfExists: true).splitCsv(header: true).map { r ->
            def bam = file(r.bam, checkIfExists: true)
            tuple(r.donor, r.stratum, bam, file("${r.bam}.bai", checkIfExists: true),
                  file(r.barcodes, checkIfExists: true), libtypeOf(r), r.prefix ?: '')
        }
        MAKE_PSEUDOREPS(pr_in)
        units = MAKE_PSEUDOREPS.out.bams.flatMap { donor, stratum, lib, bams, bais ->
            def bl = bams instanceof List ? bams : [bams]
            bl.collect { b ->
                def unit = b.name.replaceFirst(/\.bam$/, '')
                def ct = unit.substring(donor.length() + 2).replaceFirst(/__rep\d+$/, '')
                tuple([unit: unit, donor: donor, stratum: stratum, celltype: ct, libtype: lib], b, file("${b}.bai"))
            }
        }
    } else {
        def rows = channel.fromPath(params.units, checkIfExists: true).splitCsv(header: true).map { r ->
            def meta = [unit: r.unit, donor: r.donor, stratum: r.stratum, celltype: r.celltype, libtype: libtypeOf(r)]
            tuple(meta, file(r.bam, checkIfExists: true))
        }.branch { meta, bam ->
            indexed: file("${bam}.bai").exists()
            unindexed: true
        }
        units = rows.indexed.map { meta, bam -> tuple(meta, bam, file("${bam}.bai")) }.mix(INDEX_BAM(rows.unindexed))
    }
    if (keep) units = units.filter { meta, bam, bai -> meta.celltype in keep }

    def bed = SITES_BED(file(params.sites, checkIfExists: true))
    def counts = QUANTIFY(units, bed, fasta, fai)
    def units_csv = units.map { meta, bam, bai -> [meta.unit, meta.donor, meta.stratum, meta.celltype, meta.libtype].join(',') }
        .collectFile(name: 'units.csv', seed: 'unit,donor,stratum,celltype,libtype', newLine: true, sort: true,
                     storeDir: "${params.outdir}/prepare")
        .first()
    PREPARE(units_csv, counts.collect())
    def empirical = PREPARE.out.empirical

    def cts = units.map { meta, bam, bai -> meta.celltype }.unique()
    DESIGNS(cts, empirical, PREPARE.out.strata)

    def shards = DESIGNS.out.shards.flatMap { ct, f -> (f instanceof List ? f : [f]).collect { g -> tuple(ct, g) } }
    def test_in = null
    def jc_scores = channel.empty()
    def jc_runtime = channel.empty()
    if (params.spike_mode == 'read') {
        def bams_by_ct = units.map { meta, bam, bai -> tuple(meta.celltype, meta.unit, bam, bai) }.groupTuple()
        def spike_in = shards.combine(DESIGNS.out.tables, by: 0).combine(bams_by_ct, by: 0)
        SPIKE_PILEUP(spike_in, empirical, units_csv, fasta, fai)
        test_in = SPIKE_PILEUP.out.counts
        if (params.jacusa) {
            JACUSA2_CALL2(spike_in, units_csv, fasta, fai)
            jc_scores = JACUSA2_CALL2.out.scores
            jc_runtime = JACUSA2_CALL2.out.runtime
        }
    } else {
        test_in = shards.combine(DESIGNS.out.counts, by: 0)
    }
    TEST(test_in)

    EVALUATE(TEST.out.pvalues.collect(),
             DESIGNS.out.tables.map { ct, d, t, a -> t }.collect(),
             DESIGNS.out.tables.map { ct, d, t, a -> d }.collect(),
             TEST.out.runtime.mix(jc_runtime).collect(),
             jc_scores.collect().ifEmpty([]))
    PLOT(EVALUATE.out)

    def manifest_inputs = channel.fromPath([params.units ?: params.pseudorep_input, params.sites]).collect()
    MANIFEST(manifest_inputs, PLOT.out.collect())
}
