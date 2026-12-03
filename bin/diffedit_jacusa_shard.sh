#!/usr/bin/env bash
# JACUSA2 call-2 for a shard of designs (diffedit_sim.nf JACUSA2_CALL2), run the way a user would: one BAM per
# replicate, the group-A and group-B replicates as the two comma-separated conditions. For every design, each unit BAM
# is cut to the reads overlapping the design's sites; for group-B units the reads overlapping planted sites are
# replaced by the same spiked reads SPIKE_PILEUP counted (same extraction, read order, libtype and seed seed*16+k).
# Options follow the original manuscript (call-2 -c 10 -m 30 -q 30 -P <libtype>); -A reports every site that passes
# the coverage filter, so a site without a score was not tested. The score is kept; the call rule is applied in
# diffedit_evaluate.R.
# Usage: diffedit_jacusa_shard.sh <ids.txt> <truth.tsv> <assignment.tsv> <designs.tsv> <units.csv> <fasta> <bindir>
#        <qual> <min_cov> <threads> <java_mem_mb> <out.tsv> <runtime.tsv>
# Unit BAMs (<unit>.bam + .bai) must be in the working directory.
set -euo pipefail
ids=$1; truth=$2; asg=$3; designs=$4; units=$5; fasta=$6; bin=$7; qual=$8; mincov=$9; threads=${10}; jmem=${11}
out=${12}; rtf=${13}
col() { head -1 "$1" | tr "$2" '\n' | grep -nx "$3" | cut -d: -f1; }
jar=$(ls "${CONDA_PREFIX}"/share/jacusa2-*/JACUSA_v*.jar | head -n1)
tc=(design_id site chr pos ref truth direction q); declare -A ti
for c in "${tc[@]}"; do ti[$c]=$(col "$truth" '\t' "$c"); done
u_lib=$(col "$units" ',' libtype || true); u_unit=$(col "$units" ',' unit)
sd=$(col "$designs" '\t' seed); dd=$(col "$designs" '\t' design_id)
libof() {
  if [[ -n "$u_lib" ]]; then awk -F',' -v u="$1" -v a="$u_unit" -v l="$u_lib" 'NR > 1 && $a == u { print $l }' "$units"
  else echo forward; fi
}
printf 'design_id\tsite\tmethod\tscore\n' > "$out"
mkdir -p _jc
nd=0; nsites=0; secs=0; status=0
while read -r d; do
  rm -rf _jc/*
  awk -F'\t' -v d="$d" -v a="${ti[design_id]}" -v s="${ti[site]}" -v c="${ti[chr]}" -v p="${ti[pos]}" -v r="${ti[ref]}" \
    'NR > 1 && $a == d { print $c "\t" $p "\t" $r "\t" $s }' "$truth" | sort -k1,1 -k2,2n > _jc/sites.tsv
  [[ -s _jc/sites.tsv ]] || continue
  awk -F'\t' '{ print $1 "\t" $2 - 1 "\t" $2 }' _jc/sites.tsv > _jc/design.bed
  awk -F'\t' -v d="$d" -v a="${ti[design_id]}" -v t="${ti[truth]}" -v c="${ti[chr]}" -v p="${ti[pos]}" -v r="${ti[ref]}" \
    -v o="${ti[direction]}" -v q="${ti[q]}" 'NR > 1 && $a == d && $t == "alternative" { print $c "\t" $p "\t" $r "\t" $o "\t" $q }' \
    "$truth" | sort -k1,1 -k2,2n > _jc/alt.tsv
  seed=$(awk -F'\t' -v d="$d" -v a="$dd" -v s="$sd" 'NR > 1 && $a == d { print $s }' "$designs")
  lib=""
  for g in A B; do
    k=0; bams=()
    for u in $(awk -F'\t' -v d="$d" -v g="$g" 'NR > 1 && $1 == d && $3 == g { print $2 }' "$asg"); do
      k=$((k + 1))
      ul=$(libof "$u"); [[ -z "$lib" ]] && lib=$ul
      [[ "$ul" == "$lib" ]] || { echo "units of design $d have different libtypes" >&2; exit 1; }
      o=_jc/${g}${k}.bam
      if [[ $g == B && -s _jc/alt.tsv ]]; then
        { printf 'chr\tpos\tref\tdirection\tq\n'; cat _jc/alt.tsv; } > _jc/alt_sites.tsv
        awk -F'\t' '{ print $1 "\t" $2 - 1 "\t" $2 }' _jc/alt.tsv > _jc/alt.bed
        samtools view -b -M -L _jc/alt.bed -o _jc/sub.bam "$u.bam"
        samtools index _jc/sub.bam
        python3 "$bin/diffedit_spike.py" --bam _jc/sub.bam --sites _jc/alt_sites.tsv --libtype "$ul" \
          --seed $((seed * 16 + k)) --out _jc/spiked.bam --log _jc/log.tsv
        samtools view _jc/sub.bam | cut -f1 | sort -u > _jc/sub.names
        samtools view -b -M -L _jc/design.bed -N ^_jc/sub.names -o _jc/rest.bam "$u.bam"
        samtools merge -f -@ "$threads" -o - _jc/rest.bam _jc/spiked.bam | samtools sort -@ "$threads" -o "$o" -
      else
        samtools view -b -M -L _jc/design.bed -o "$o" "$u.bam"
      fi
      samtools index "$o"
      bams+=("$o")
    done
    if [[ $g == A ]]; then ca=$(IFS=,; echo "${bams[*]}"); else cb=$(IFS=,; echo "${bams[*]}"); fi
  done
  case $lib in
    forward) P=FR-SECONDSTRAND; plus=+ ;;
    reverse) P=RF-FIRSTSTRAND; plus=+ ;;
    *) P=UNSTRANDED; plus=. ;;
  esac
  t0=$(date +%s.%N)
  rc=0
  java -Xmx${jmem}m -jar "$jar" call-2 -r _jc/out.txt -p "$threads" -P "$P" -R "$fasta" -b _jc/design.bed \
    -c "$mincov" -m "$qual" -q "$qual" -A "$ca" "$cb" > _jc/jacusa.log 2>&1 || rc=$?
  secs=$(awk -v a="$secs" -v t0="$t0" -v t1="$(date +%s.%N)" 'BEGIN { printf "%.3f", a + t1 - t0 }')
  if [[ $rc -ne 0 ]]; then cat _jc/jacusa.log >&2; status=$rc; continue; fi
  # A-to-G sites (ref A) are read on the + strand, T-to-C sites (ref T) on the - strand; unstranded rows are '.'.
  awk -F'\t' -v OFS='\t' -v d="$d" -v plus="$plus" '
    NR == FNR { want[$1 ":" $2] = ($3 == "T" && plus == "+") ? "-" : plus; site[$1 ":" $2] = $4; next }
    /^#/ { next }
    { key = $1 ":" $3; if ((key in want) && $6 == want[key]) print d, site[key], "jacusa2", $5 }
  ' _jc/sites.tsv _jc/out.txt >> "$out"
  nd=$((nd + 1)); nsites=$((nsites + $(wc -l < _jc/sites.tsv)))
done < "$ids"
rm -rf _jc
printf 'method\tseconds\texit\tn_designs\tn_sites\njacusa2\t%s\t%s\t%s\t%s\n' "$secs" "$status" "$nd" "$nsites" > "$rtf"
