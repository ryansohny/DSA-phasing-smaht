#!/bin/bash
# One-off: call m6A with `ft predict-m6a` on a PacBio Fiber-seq HiFi BAM that has
# kinetics but no m6A (e.g. pre-ICS-13.3 Revio cells, jasmine < 2.3). Writes
# <in>.m6a.bam next to the input (kinetics dropped: the pipeline never reads them),
# atomically; the input is left untouched. Point the manifest at the .m6a.bam.
#
#   mkdir -p _m6a_logs
#   sbatch predict_m6a.sh /path/to/m84270_..._s2.hifi_reads.F10_bc2078.bam
#
#SBATCH --job-name=predict_m6a
#SBATCH --account=cpu-g2-stergachislab
#SBATCH --partition=cpu-g2
# Sized from a 2k-read test: 1.5 GB RSS, ~6 ms/read on 8 threads -> ~7 h for a
# ~4M-read cell at 8 threads; 16 threads + 24 h leaves headroom.
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=1-00:00:00
#SBATCH --output=_m6a_logs/%j.log
set -euo pipefail

in="$1"
out="${in%.bam}.m6a.bam"
tmp="$out.tmp"
t="${SLURM_CPUS_PER_TASK:-1}"
export OMP_NUM_THREADS="$t"

source /mmfs1/gscratch/stergachislab/mhsohny/Miniconda/etc/profile.d/conda.sh
set +u; conda activate base; set -u   # base has samtools
FT=/mmfs1/home/mhsohny/.cargo/bin/ft

[[ -s "$out" ]] && { echo "$out exists, skipping"; exit 0; }
echo "[$(date)] $($FT --version) predict-m6a $in -> $out"
# ft 0.13 logs one "FIRE: no msp annotations" WARN per read here; drop just that line
"$FT" predict-m6a -t "$t" "$in" "$tmp" 2> >(grep -v "no msp annotations on record" >&2)

# verify m6A landed (MM A+a entry) before publishing the output
# (samtools head + no grep -q: an early-exiting reader would SIGPIPE under pipefail)
samtools head -h 0 -n 100 "$tmp" | cut -f 12- | tr '\t' '\n' | grep '^MM:Z:.*A+a' > /dev/null
mv "$tmp" "$out"
echo "[$(date)] done -> $out"
