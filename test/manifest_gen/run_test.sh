#!/usr/bin/env bash
# Test for workflow/scripts/make-manifest.py.
# Requires a python with defopt + pandas (the workflow conda env, env.yml).
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
script="$repo/workflow/scripts/make-manifest.py"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

# 1) Golden test: generated outputs match the committed expected files.
python "$script" "$here/input.tsv" \
    --manifest "$tmp/manifest.tbl" \
    --decode "$tmp/decode.tsv" \
    --config "$tmp/config.yaml" \
    --merge-config "$tmp/merge.yaml"
diff "$here/expected_manifest.tbl" "$tmp/manifest.tbl"
diff "$here/expected_decode.tsv" "$tmp/decode.tsv"
sed "s|@TMP@|$tmp|" "$here/expected_config.yaml" | diff - "$tmp/config.yaml"
sed "s|@TMP@|$tmp|" "$here/expected_merge.yaml" | diff - "$tmp/merge.yaml"
echo "PASS: manifest + decode + config + merge config match golden files"

# 2) Unsupported platform (Ultima 'M') must raise.
printf '/x/SMHT005-3A-XX-M59-M001-uwsc-SMAFIZZZ-ug100_GRCh38.aligned.sorted.cram\t/r\t/d\t/o\n' \
    > "$tmp/bad.tsv"
if python "$script" "$tmp/bad.tsv" --manifest "$tmp/x.tbl" --decode "$tmp/x.tsv" --config "$tmp/x.yaml" 2>/dev/null; then
    echo "FAIL: unsupported platform did not raise" >&2
    exit 1
fi
echo "PASS: unsupported platform raises"

# 3) --merge-config with more than one donor must raise (stage 2 is per donor).
{ cat "$here/input.tsv"
  printf '/cram/SMHT004-3A-XX-M59-B001-broad-SMAFITEST05-pbmm2_1.13.0_GRCh38.aligned.sorted.cram\t/ref/hg38.analysisSet.fa\t/dsa/DSA_SMHT004.fasta\t/out/SMHT005\n'
} > "$tmp/two_donors.tsv"
if python "$script" "$tmp/two_donors.tsv" --manifest "$tmp/y.tbl" --decode "$tmp/y.tsv" \
    --config "$tmp/y.yaml" --merge-config "$tmp/y_merge.yaml" 2>/dev/null; then
    echo "FAIL: multi-donor --merge-config did not raise" >&2
    exit 1
fi
test ! -e "$tmp/y.tbl"  # validation runs before anything is written
echo "PASS: multi-donor --merge-config raises"

# 4) Non-SMaHT rows (11 columns): two unaligned BAMs of one sample, ref NA.
printf '%s\tNA\t/dsa/hg002.fa\t/out/HG002\tHG002-sperm\tHG002\tsperm\tpacbio\ttrue\tMATERNAL\tPATERNAL\n' \
    /bam/m1.hifi_reads.bam /bam/m2.hifi_reads.bam > "$tmp/custom.tsv"
python "$script" "$tmp/custom.tsv" --manifest "$tmp/c.tbl" --decode "$tmp/c.tsv" \
    --config "$tmp/c.yaml" --merge-config "$tmp/c_merge.yaml"
diff <(printf 'sample\tdsa\tbam\th1_tag\th2_tag\tplatform\tfiber-seq\n'
       for b in m1 m2; do printf 'HG002-sperm\t/dsa/hg002.fa\t/bam/%s.hifi_reads.bam\tMATERNAL\tPATERNAL\tpacbio\ttrue\n' $b; done) \
    "$tmp/c.tbl"
# one decode row per sample, CRAMs joined; NA fields kept as the literal "NA"
test "$(tail -n +2 "$tmp/c.tsv" | wc -l)" -eq 1
python - "$tmp/c.tsv" <<'PY'
import csv, sys
(r,) = csv.DictReader(open(sys.argv[1]), delimiter="\t")
assert (r["sample"], r["donor"], r["tissue_alias"], r["platform"], r["assay"]) == (
    "HG002-sperm", "HG002", "sperm", "PacBio", "Fiber-seq"), r
assert r["cram"] == "/bam/m1.hifi_reads.bam,/bam/m2.hifi_reads.bam", r["cram"]
assert r["tissue"] == "NA" and r["reference"] == "NA", r
PY
! grep -q cram_reference "$tmp/c.yaml"  # all refs NA -> no cram_reference
grep -q '^output_dir: /out/HG002$' "$tmp/c_merge.yaml"
echo "PASS: non-SMaHT rows"

# 5) Non-SMaHT sample without a '<donor>-<tissue>' shape must raise.
sed 's/HG002-sperm/HG002sperm/' "$tmp/custom.tsv" > "$tmp/bad_custom.tsv"
if python "$script" "$tmp/bad_custom.tsv" --manifest "$tmp/z.tbl" --decode "$tmp/z.tsv" \
    --config "$tmp/z.yaml" 2>/dev/null; then
    echo "FAIL: dashless custom sample did not raise" >&2
    exit 1
fi
echo "PASS: dashless custom sample raises"
