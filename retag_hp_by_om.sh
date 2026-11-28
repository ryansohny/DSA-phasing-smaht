#!/bin/bash
# Backfill: re-gate HP on the ORIGINAL mapq (om tag) for the PacBio per-tissue DSA
# CRAMs. They were haplotagged with reset_mapq=60 / reset_mapq_before=true, so HP
# landed on every mapped read. Per read: oh = haplotype from contig (always);
# HP = same but ONLY when om>=1, else HP removed. MAPQ left at 60. In-place, atomic.
#
#   mkdir -p _hp_om_logs
#   N=$(ls /mmfs1/gscratch/stergachislab/mhsohny/SMaHT/PhaseI/Production_Donors/SMHT0*/PacBio/*-minimap2_2.31_DSA.aligned.sorted.cram | wc -l)
#   sbatch --array=0-$((N-1)) retag_hp_by_om.sh
#
#SBATCH --job-name=retag_om
#SBATCH --partition=compute-ultramem
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=_hp_om_logs/%A_%a.log
set -euo pipefail

SCRIPT=/mmfs1/gscratch/stergachislab/mhsohny/Tools/DSA-phasing/workflow/scripts/retag-hp-by-om.py
source /mmfs1/gscratch/stergachislab/mhsohny/Miniconda/etc/profile.d/conda.sh
set +u; conda activate base; set -u   # conda hooks use unbound vars; -u would abort. base has samtools + python(pysam)

shopt -s nullglob
CRAMS=(/mmfs1/gscratch/stergachislab/mhsohny/SMaHT/PhaseI/Production_Donors/SMHT0*/PacBio/*-minimap2_2.31_DSA.aligned.sorted.cram)
idx="${SLURM_ARRAY_TASK_ID:-0}"
# guard: oversized array (or missing --array) no-ops instead of unbound-var crash under set -u
if (( idx >= ${#CRAMS[@]} )); then
    echo "index $idx >= ${#CRAMS[@]} file(s); nothing to do"; exit 0
fi
cram="${CRAMS[$idx]}"
t="${SLURM_CPUS_PER_TASK:-4}"
echo "[$(date)] task $idx -> $cram"

# reference is whatever this CRAM was built against (from its @SQ UR: field)
dsa=$(samtools view -H "$cram" | awk -F'\t' \
      '{for(i=1;i<=NF;i++) if($i ~ /^UR:/){sub(/^UR:/,"",$i); print $i; exit}}')
test -s "$dsa"

tmp="${cram%.cram}.omhp.cram"
samtools view -b -@ "$t" -T "$dsa" "$cram" \
  | python "$SCRIPT" \
  | samtools view -C -@ "$t" -T "$dsa" \
      --output-fmt-option embed_ref=1 \
      --output-fmt-option store_md=1 \
      --output-fmt-option store_nm=1 \
      --write-index -o "$tmp"

mv "$tmp" "$cram"
mv "$tmp.crai" "$cram.crai"
echo "[$(date)] done -> $cram"
