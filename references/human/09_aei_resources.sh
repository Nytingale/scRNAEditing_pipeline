#!/bin/bash
# Resources for the per-cell Alu editing index (AEI; conf/aei_hg38.config). The pipeline reimplements
# RNAEditingIndexer (https://github.com/a2iEditing/RNAEditingIndexer, commit 80ab14a) and reads these files:
#   --aei_genome_index       hg38.analysisSet.fa.ucscHg38Alu.GenomeIndex.jsd  (PileupToCount index of the Alu BED)
#   --aei_snp_alleles        dbSNP156_common_plus_alu.tsv.gz  (+ strand SNV alleles of dbSNP 156 common records at
#                            Alu positions: chr, pos, al; the only SNP records the indexer applies)
#   --aei_refseq_strand_bed  refseq_single_strand_alu.bed.gz  (Alu inside RefSeq curated genes of one strand only:
#                            sets the orientation call of stranded samples)
#   --aei_refseq_alu_strand  refseq_alu_strand_indexer.tsv.gz  (per-Alu strand as the indexer derives it from RefSeq
#                            and GTEx: unstranded samples; 09b_aei_refseq_alu_strand.R)
# --aei_regions_bed and --aei_javautils_jar point into the RNAEditingIndexer install itself.
#
# Usage: REFDIR=<dir> RNAEI=<RNAEditingIndexer dir> bash 09_aei_resources.sh
# Needs java and bedtools (AEI environment) and bcftools on PATH, and Rscript with data.table (RSCRIPT=<path> if
# the first Rscript on PATH lacks it, e.g. the scRNAEditing environment's).
# REFDIR must hold hg38.analysisSet.fa (01_download_genome_and_gtf.sh) and dbSNP156_GRCh38.vcf.gz
# (02_download_dbsnp_vcf.sh). About 1 h and 48 GB memory. Output: $REFDIR/aei/
set -euo pipefail
REFDIR="${REFDIR:-$PWD}"
RNAEI="${RNAEI:?RNAEI=<RNAEditingIndexer install directory>}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RES=$RNAEI/Resources
ALU=$RES/Regions/HomoSapiens/ucscHg38Alu.bed.gz
REFSEQ=$RES/RefSeqAnnotations/HomoSapiens/ucscHg38RefSeqCurated.bed.gz
GTEX=$RES/GenesExpression/HomoSapiens/ucscHg38GTExGeneExpression.bed.gz
JAR=$RNAEI/lib/EditingIndexJavaUtils.jar
for f in "$ALU" "$REFSEQ" "$GTEX" "$JAR" "$REFDIR/hg38.analysisSet.fa" "$REFDIR/dbSNP156_GRCh38.vcf.gz"; do
    [ -s "$f" ] || { echo "missing $f" >&2; exit 1; }
done
O=$REFDIR/aei; mkdir -p "$O"
T=$(mktemp -d -p "$O"); trap 'rm -rf "$T"' EXIT

# 1. GenomeIndex of every Alu on the mapping genome
[ -s "$O/hg38.analysisSet.fa.ucscHg38Alu.GenomeIndex.jsd" ] ||
    java -jar "$JAR" GenerateIndex -i "$ALU" -g "$REFDIR/hg38.analysisSet.fa" \
        -o "$O/hg38.analysisSet.fa.ucscHg38Alu.GenomeIndex.jsd" -b "$(command -v bedtools)"

# 2. dbSNP 156 common records -> one line per position: REF base, then single-base ALT alleles in VCF order;
#    + strand positions inside an Alu; alleles kept once each, A/C/G/T only
bcftools query -i 'INFO/COMMON=1' -f '%CHROM\t%POS\t%REF\t%ALT\n' "$REFDIR/dbSNP156_GRCh38.vcf.gz" |
    awk 'BEGIN{FS=OFS="\t"}
        { key=$1"\t"$2
          if (!(key in obs)) { obs[key]=substr($3,1,1); ord[++n]=key }
          if (length($3)==1) { na=split($4,alt,","); for (i=1;i<=na;i++) if (length(alt[i])==1) obs[key]=obs[key] alt[i] } }
        END { for (i=1;i<=n;i++) { split(ord[i],p,"\t"); print p[1],p[2]-1,p[2],obs[ord[i]] } }' |
    bedtools intersect -u -a - -b "$ALU" |
    awk 'BEGIN{OFS="\t"; print "chr","pos","al"}
        { u=""; for (j=1;j<=length($4);j++) { c=substr($4,j,1); if (c ~ /^[ACGT]$/ && index(u,c)==0) u=u c }
          if (u != "") print $1,$3,u }' |
    gzip > "$O/dbSNP156_common_plus_alu.tsv.gz"

# 3. Alu inside RefSeq curated genes of one strand only
for s in + -; do
    zcat "$REFSEQ" | awk -v s="$s" 'BEGIN{OFS="\t"} $6==s{print $1,$2,$3}' | sort -k1,1 -k2,2n | bedtools merge > "$T/g$s.bed"
done
zcat "$ALU" | cut -f1-3 | sort -k1,1 -k2,2n | bedtools merge > "$T/alu.bed"
for s in + -; do o=$([ "$s" = + ] && echo - || echo +)
    bedtools subtract -a "$T/g$s.bed" -b "$T/g$o.bed" | bedtools intersect -a - -b "$T/alu.bed" | sort -k1,1 -k2,2n |
        bedtools merge | awk -v s="$s" 'BEGIN{OFS="\t"}{print $1,$2,$3,s}'
done | sort -k1,1 -k2,2n | gzip > "$O/refseq_single_strand_alu.bed.gz"

# 4. per-Alu RefSeq / GTEx strand (unstranded mode)
"${RSCRIPT:-Rscript}" "$HERE/09b_aei_refseq_alu_strand.R" "$ALU" "$REFSEQ" "$GTEX" "$O/refseq_alu_strand_indexer.tsv.gz"
ls -la "$O"
