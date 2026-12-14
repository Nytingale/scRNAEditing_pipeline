#!/bin/bash
# ============================================================================
# Download a Xenopus reference for scRNAEditing: GENOME=xenTro10 | xenLae10
# ============================================================================
#
# Same sources as the original study (notebooks scRNA_Xen_Dev_AMK / scRNA_Xen_AnimalCap_KNN); the gene IDs of
# extended_annots_<genome>.RData (LOC..., RefSeq) confirm NCBI RefSeq annotation, not Xenbase.
#   xenTro10: UCSC goldenPath xenTro10 (FASTA, chrom.sizes, genes/ncbiRefSeq.gtf.gz); UCSC names chr1-10 already
#             match the extended annotations and xenTro10_SNPs_GRanges.RData. chrUn / chrM stay in the FASTA.
#   xenLae10: NCBI RefSeq GCF_017654675.1 (Xenopus_laevis_v10.1); the 18 assembled chromosomes and MT are renamed
#             from RefSeq accessions to chr<molecule> (chr1L ... chr9_10S, chrMT) with the assembly report, as for
#             obim; unplaced scaffolds keep their accessions and stay in the FASTA.
# Main chromosomes (chrom.sizes, chrlist_main_chrs.txt): chr1-10 / chr1-8 L,S + chr9_10L,S.
#
# Usage:
#   GENOME=xenTro10 REFDIR=<dir> bash 01_download_genome_and_gtf.sh
#
# Output in $REFDIR: <genome>.fa (+ .fai, .dict), <genome>.ncbiRefSeq.gtf, <genome>.chrom.sizes,
#   chrlist_main_chrs_<genome>.txt, download_provenance_genome_<genome>.txt (+ chr_name_conv_xenLae10.txt)
# ============================================================================

set -euo pipefail

G=${GENOME:?GENOME=xenTro10|xenLae10}
REFDIR="${REFDIR:-$PWD}"
mkdir -p "$REFDIR"
cd "$REFDIR"
echo "=== $(date) === $G in $REFDIR ==="

md5check() {  # file, expected
    local got; got=$(md5sum "$1" | cut -d' ' -f1)
    [ "$2" = "$got" ] || { echo "ERROR: md5 mismatch for $1 ($got vs $2)" >&2; exit 1; }
}

case "$G" in
xenTro10)
    URL=https://hgdownload.soe.ucsc.edu/goldenPath/xenTro10/bigZips
    wget -q -O md5sum.xenTro10.txt "$URL/md5sum.txt"
    wget -q -O md5sum.xenTro10.genes.txt "$URL/genes/md5sum.txt"
    for f in xenTro10.fa.gz xenTro10.chrom.sizes; do
        [ -f "$f.dl" ] || wget -q -O "$f.dl" "$URL/$f"
        md5check "$f.dl" "$(awk -v f="$f" '$2 == f {print $1}' md5sum.xenTro10.txt)"
    done
    [ -f ncbiRefSeq.gtf.gz.dl ] || wget -q -O ncbiRefSeq.gtf.gz.dl "$URL/genes/ncbiRefSeq.gtf.gz"
    md5check ncbiRefSeq.gtf.gz.dl "$(awk '$2 == "ncbiRefSeq.gtf.gz" {print $1}' md5sum.xenTro10.genes.txt)"
    [ -f xenTro10.fa ] || { zcat xenTro10.fa.gz.dl > xenTro10.fa.tmp && mv xenTro10.fa.tmp xenTro10.fa; }
    [ -f xenTro10.ncbiRefSeq.gtf ] || { zcat ncbiRefSeq.gtf.gz.dl > xenTro10.ncbiRefSeq.gtf.tmp && mv xenTro10.ncbiRefSeq.gtf.tmp xenTro10.ncbiRefSeq.gtf; }
    MAIN='^chr([1-9]|10)$'; NMAIN=10
    SRC_FA="$URL/xenTro10.fa.gz"; SRC_GTF="$URL/genes/ncbiRefSeq.gtf.gz"
    ;;
xenLae10)
    ACC=GCF_017654675.1_Xenopus_laevis_v10.1
    URL=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/017/654/675/$ACC
    wget -q -O md5checksums.xenLae10.ncbi.txt "$URL/md5checksums.txt"
    for f in "${ACC}_genomic.fna.gz" "${ACC}_genomic.gtf.gz" "${ACC}_assembly_report.txt"; do
        [ -f "$f" ] || wget -q -O "$f" "$URL/$f"
        md5check "$f" "$(awk -v f="./$f" '$2 == f {print $1}' md5checksums.xenLae10.ncbi.txt)"
    done
    grep -v '^#' "${ACC}_assembly_report.txt" | \
        awk -F'\t' '$2 == "assembled-molecule" {print $7 "\tchr" $3}' > chr_name_conv_xenLae10.txt
    [ "$(wc -l < chr_name_conv_xenLae10.txt)" -eq 19 ] || { echo "ERROR: expected 18 chromosomes + MT" >&2; exit 1; }
    if [ ! -f xenLae10.fa ]; then
        zcat "${ACC}_genomic.fna.gz" | awk -F'\t' 'NR == FNR {m[$1] = $2; next}
            /^>/ {n = substr($1, 2); sub(/ .*/, "", n); print ">" (n in m ? m[n] : n); next} {print}' \
            chr_name_conv_xenLae10.txt - > xenLae10.fa.tmp
        mv xenLae10.fa.tmp xenLae10.fa
    fi
    if [ ! -f xenLae10.ncbiRefSeq.gtf ]; then
        zcat "${ACC}_genomic.gtf.gz" | awk 'BEGIN {FS = OFS = "\t"} NR == FNR {m[$1] = $2; next}
            /^#/ {print; next} {if ($1 in m) $1 = m[$1]; print}' chr_name_conv_xenLae10.txt - > xenLae10.ncbiRefSeq.gtf.tmp
        mv xenLae10.ncbiRefSeq.gtf.tmp xenLae10.ncbiRefSeq.gtf
    fi
    MAIN='^chr[0-9_]+[LS]$'; NMAIN=18
    SRC_FA="$URL/${ACC}_genomic.fna.gz"; SRC_GTF="$URL/${ACC}_genomic.gtf.gz"
    ;;
*) echo "ERROR: GENOME must be xenTro10 or xenLae10" >&2; exit 1 ;;
esac

[ -f "$G.fa.fai" ] || samtools faidx "$G.fa"
[ -f "$G.dict" ] || gatk CreateSequenceDictionary -R "$G.fa" -O "$G.dict"
cut -f1,2 "$G.fa.fai" | grep -E "${MAIN/\$/	}" | sort -k1,1V > "$G.chrom.sizes"
cut -f1 "$G.chrom.sizes" > "chrlist_main_chrs_$G.txt"
[ "$(wc -l < "chrlist_main_chrs_$G.txt")" -eq "$NMAIN" ] || { echo "ERROR: expected $NMAIN main chromosomes" >&2; exit 1; }
n_gtf=$(cut -f1 "$G.ncbiRefSeq.gtf" | grep -v '^#' | sort -u | grep -c -E "$MAIN" || true)
[ "$n_gtf" -eq "$NMAIN" ] || { echo "ERROR: GTF has $n_gtf of $NMAIN main chromosomes" >&2; exit 1; }

{
    echo "# Reference genome and annotation provenance ($G)"
    echo "# Generated: $(date -u '+%F %T') UTC"
    echo "Genome FASTA: $G.fa  <- $SRC_FA"
    echo "  md5 ($G.fa): $(md5sum "$G.fa" | cut -d' ' -f1); sequences: $(wc -l < "$G.fa.fai"); main: $NMAIN"
    echo "Gene annotation: $G.ncbiRefSeq.gtf  <- $SRC_GTF"
    echo "  md5 ($G.ncbiRefSeq.gtf): $(md5sum "$G.ncbiRefSeq.gtf" | cut -d' ' -f1)"
} > "download_provenance_genome_$G.txt"
rm -f xenTro10.fa.gz.dl "${ACC:-none}_genomic.fna.gz"
echo "=== $(date) === Done $G ==="
