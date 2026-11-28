#!/bin/bash
# TEMP backfill: add HP/oh haplotype tags to PacBio Fiber-seq CRAMs whose stage-1
# haplotag used the wrong h1/h2 manifest tags (contigs are *haplotype1/2*, so h1/h2
# never matched and HP was dropped). Re-tags by contig name, in place, atomically.
#
#   N=$(ls /mmfs1/gscratch/stergachislab/mhsohny/SMaHT/PhaseI/Production_Donors/SMHT0*/PacBio/Fiber-seq/*.aligned.sorted.cram | wc -l)
#   sbatch --array=0-$((N-1)) retag_fiber_hp.sh
#
#SBATCH --job-name=retag_fiber
#SBATCH --account=stergachislab
#SBATCH --partition=compute-ultramem
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=_fiber_retag_logs/%A_%a.log
set -euo pipefail

SCRIPT=/mmfs1/gscratch/stergachislab/mhsohny/Tools/DSA-phasing/workflow/scripts/haplotag-reads-by-asm.py
source /mmfs1/gscratch/stergachislab/mhsohny/Miniconda/etc/profile.d/conda.sh
set +u; conda activate base; set -u   # conda hooks use unbound vars; -u would abort. base has samtools + python(pysam,defopt,pandas,tqdm)

shopt -s nullglob
CRAMS=(/mmfs1/gscratch/stergachislab/mhsohny/SMaHT/PhaseI/Production_Donors/SMHT0*/PacBio/Fiber-seq/*.aligned.sorted.cram)
idx="${SLURM_ARRAY_TASK_ID:-0}"
# guard: oversized array (or missing --array) no-ops instead of unbound-var crash under set -u
if (( idx >= ${#CRAMS[@]} )); then
    echo "index $idx >= ${#CRAMS[@]} file(s); nothing to do"; exit 0
fi
cram="${CRAMS[$idx]}"
echo "[$(date)] task $idx -> $cram"

# idempotent: skip if already HP-tagged
if samtools view "$cram" 2>/dev/null | head -n 1000 | grep -q 'HP:i:'; then
    echo "already tagged, skipping"; exit 0
fi

# reference is whatever this CRAM was built against (from its @SQ UR: field)
dsa=$(samtools view -H "$cram" | awk -F'\t' \
      '{for(i=1;i<=NF;i++) if($i ~ /^UR:/){sub(/^UR:/,"",$i); print $i; exit}}')
test -s "$dsa"

tmp="${cram%.cram}.hp.cram"
python "$SCRIPT" "$cram" - -t "$SLURM_CPUS_PER_TASK" -m 1 \
  | samtools view -C -@ "$SLURM_CPUS_PER_TASK" -T "$dsa" \
      --output-fmt-option embed_ref=1 \
      --output-fmt-option store_md=1 \
      --output-fmt-option store_nm=1 \
      --write-index -o "$tmp"

# verify the tag landed before clobbering the original
samtools view "$tmp" | head -n 1000 | grep -q 'HP:i:'
mv "$tmp" "$cram"
mv "$tmp.crai" "$cram.crai"
echo "[$(date)] done -> $cram"
