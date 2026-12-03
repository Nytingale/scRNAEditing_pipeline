#!/usr/bin/env bash
# Read-level spike-in for a shard of designs (diffedit_sim.nf SPIKE_PILEUP). For every design and every group-B unit,
# the reads overlapping the design's planted sites are extracted from the unit BAM, edited by diffedit_spike.py and
# piled up with the pipeline recipe (samtools mpileup -B -q 30 -Q 30 | parse_pileup_stranded.pl). The unedited
# extract is piled up too, so diffedit_assemble.R can check it reproduces the QUANTIFY counts.
# Usage: diffedit_spike_shard.sh <ids.txt> <truth.tsv> <assignment.tsv> <designs.tsv> <units.csv> <fasta> <bindir> <qual>
# Unit BAMs (<unit>.bam + .bai) must be in the working directory. Writes spiked_counts.tsv and spike_log.tsv.
set -euo pipefail
ids=$1; truth=$2; asg=$3; designs=$4; units=$5; fasta=$6; bin=$7; qual=${8:-30}
col() { head -1 "$1" | tr "$2" '\n' | grep -nx "$3" | cut -d: -f1; }
printf 'design_id\tunit\tversion\tchr\tpos\tcoverage\tvariant_cov\n' > spiked_counts.tsv
printf 'design_id\tunit\tchr\tpos\tn_eligible\tn_changed\n' > spike_log.tsv
tc=(design_id chr pos ref truth direction q); declare -A ti
for c in "${tc[@]}"; do ti[$c]=$(col "$truth" '\t' "$c"); done
u_lib=$(col "$units" ',' libtype || true); u_unit=$(col "$units" ',' unit)
sd=$(col "$designs" '\t' seed); dd=$(col "$designs" '\t' design_id)
mkdir -p _spk
while read -r d; do
  awk -F'\t' -v d="$d" -v a="${ti[design_id]}" -v t="${ti[truth]}" -v c="${ti[chr]}" -v p="${ti[pos]}" -v r="${ti[ref]}" \
      -v o="${ti[direction]}" -v q="${ti[q]}" 'NR > 1 && $a == d && $t == "alternative" { print $c "\t" $p "\t" $r "\t" $o "\t" $q }' \
      "$truth" | sort -k1,1 -k2,2n > _spk/alt.tsv
  [[ -s _spk/alt.tsv ]] || continue
  { printf 'chr\tpos\tref\tdirection\tq\n'; cat _spk/alt.tsv; } > _spk/alt_sites.tsv
  awk -F'\t' '{ print $1 "\t" $2 - 1 "\t" $2 }' _spk/alt.tsv > _spk/alt.bed
  seed=$(awk -F'\t' -v d="$d" -v a="$dd" -v s="$sd" 'NR > 1 && $a == d { print $s }' "$designs")
  k=0
  for u in $(awk -F'\t' -v d="$d" 'NR > 1 && $1 == d && $3 == "B" { print $2 }' "$asg"); do
    k=$((k + 1))
    lib=forward
    if [[ -n "$u_lib" ]]; then lib=$(awk -F',' -v u="$u" -v a="$u_unit" -v l="$u_lib" 'NR > 1 && $a == u { print $l }' "$units"); fi
    samtools view -b -M -L _spk/alt.bed -o _spk/sub.bam "$u.bam"
    samtools index _spk/sub.bam
    python3 "$bin/diffedit_spike.py" --bam _spk/sub.bam --sites _spk/alt_sites.tsv --libtype "$lib" \
      --seed $((seed * 16 + k)) --out _spk/spiked.bam --log _spk/log.tsv
    samtools index _spk/spiked.bam
    for v in sub spiked; do
      samtools mpileup -B -q "$qual" -Q "$qual" -d 1000000 -l _spk/alt.bed -f "$fasta" _spk/$v.bam 2>/dev/null \
        | perl "$bin/parse_pileup_stranded.pl" "$lib" \
        | awk -F'\t' -v d="$d" -v u="$u" -v v="$v" 'NR > 1 { print d "\t" u "\t" v "\t" $1 "\t" $2 "\t" $4 "\t" $5 }' >> spiked_counts.tsv
    done
    awk -v d="$d" -v u="$u" 'NR > 1 { print d "\t" u "\t" $0 }' _spk/log.tsv >> spike_log.tsv
  done
done < "$ids"
rm -rf _spk
