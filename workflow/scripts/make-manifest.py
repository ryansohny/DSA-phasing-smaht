#!/usr/bin/env python
# Generated with assist from Claude code (Opus 4.8)
"""Generate a DSA-phasing manifest.tbl (and a decoded metadata table) from a TSV
of SMaHT CRAM rows.

The input TSV is tab-separated with no header. SMaHT rows have 4 columns:

    CRAM    hg38_ref    DSA    output_dir

Each CRAM filename is decoded against the SMaHT lookup tables (assay, tissue,
platform) bundled in the lookups directory. The platform and Fiber-seq status
come from the platform+assay token in the filename (e.g. B004 = PacBio +
Fiber-seq).

Inputs whose names are not SMaHT names (e.g. raw PacBio `m84270_...bam`) take 7
more columns that say what the filename cannot:

    BAM  ref  DSA  output_dir  sample  donor  tissue_alias  platform  fiber-seq  h1_tag  h2_tag

`sample` must be `<donor>-<tissue>[-...]` (stage 2 groups on its 2nd field);
`ref` may be NA for unaligned BAMs. Rows sharing a sample become one sample
whose BAMs stage 1 merges.
"""

import logging
import sys
from pathlib import Path
from typing import Optional

import defopt
import pandas as pd

LOOKUP_DIR = Path(__file__).resolve().parent / "lookups"

# Platform_lookup codes (first char of the platform+assay token) collapsed to
# the three platforms the DSA-phasing pipeline understands.
PLATFORM_CLASS = {
    "A": "illumina",  # Illumina_NovaSeqX
    "B": "pacbio",  # PacBio_Revio
    "C": "illumina",  # Illumina_NovaSeq6000
    "D": "ont",  # ONT_PromethION24
    "E": "ont",  # ONT_PromethION2Solo
    "F": "ont",  # ONT_MiniONMk1B
    "G": "illumina",  # Illumina_HiSeqX
    "K": "illumina",  # Illumina_NextSeq2000
    "L": "pacbio",  # PacBio_SequelIIe
}

# Decode `platform` written for custom rows; merge-tissue.smk tests startswith("PacBio").
PLATFORM_FULL = {"pacbio": "PacBio", "ont": "ONT", "illumina": "Illumina"}

# Assay code that marks Fiber-seq (Assay_lookup.tsv).
FIBERSEQ_ASSAY = "004"

MANIFEST_COLUMNS = [
    "sample",
    "dsa",
    "bam",
    "h1_tag",
    "h2_tag",
    "platform",
    "fiber-seq",
]

DECODE_COLUMNS = [
    "sample",
    "donor",
    "demographic",
    "tissue",
    "preservation",
    "tissue_alias",
    "analyte",
    "platform",
    "assay",
    "center",
    "file_id",
    "aligner",
    "reference",
    "dsa",
    "cram",
]


def load_lookups(lookup_dir):
    """Load the assay/tissue/platform lookup tables into dicts keyed by Code."""
    assay = pd.read_csv(lookup_dir / "Assay_lookup.tsv", sep="\t", dtype=str)
    tissue = pd.read_csv(lookup_dir / "Tissue_lookup.tsv", sep="\t", dtype=str)
    platform = pd.read_csv(lookup_dir / "Platform_lookup.tsv", sep="\t", dtype=str)
    return {
        "assay": assay.set_index("Code")["Assay"].to_dict(),
        "tissue": tissue.set_index("Code").to_dict("index"),
        "platform": platform.set_index("Code")["Platform"].to_dict(),
    }


def sample_name_from_cram(cram_path):
    """Strip the trailing `-<aligner>_...cram` segment to get the sample name.

    The aligner token (e.g. `pbmm2_1.13.0_GRCh38.aligned.sorted.cram`) is the
    last dash-delimited segment, so the sample name is everything before it.
    Returns (sample_name, aligner_token).
    """
    base = Path(cram_path).name
    if "-" not in base:
        raise ValueError(f"CRAM name has no dash-delimited fields: {base!r}")
    sample, aligner_segment = base.rsplit("-", 1)
    # aligner is the part before `_GRCh38...`; fall back to the whole segment.
    aligner = aligner_segment.split("_GRCh38")[0]
    return sample, aligner


def decode_sample(sample, lookups):
    """Decode a SMaHT sample name into its constituent metadata fields."""
    fields = sample.split("-")
    if len(fields) != 7:
        raise ValueError(
            f"Expected 7 dash-delimited fields in sample {sample!r}, got {len(fields)}"
        )
    donor, tissue_code, analyte, demographic, plat_assay, center, file_id = fields

    if len(plat_assay) < 4:
        raise ValueError(
            f"Sample {sample!r}: platform+assay token {plat_assay!r} is too short"
        )
    plat_code, assay_code = plat_assay[0], plat_assay[1:]

    if plat_code not in lookups["platform"]:
        raise ValueError(
            f"Sample {sample!r}: unknown platform code {plat_code!r} "
            f"(token {plat_assay!r})"
        )
    if plat_code not in PLATFORM_CLASS:
        raise ValueError(
            f"Sample {sample!r}: platform {lookups['platform'][plat_code]!r} "
            f"(code {plat_code!r}) is not supported by the DSA-phasing pipeline "
            f"(pacbio/ont/illumina only)"
        )
    if assay_code not in lookups["assay"]:
        raise ValueError(
            f"Sample {sample!r}: unknown assay code {assay_code!r} "
            f"(token {plat_assay!r})"
        )
    if tissue_code not in lookups["tissue"]:
        raise ValueError(f"Sample {sample!r}: unknown tissue code {tissue_code!r}")

    tissue_row = lookups["tissue"][tissue_code]
    return {
        "donor": donor,
        "demographic": demographic,
        "tissue": tissue_row["Tissue"],
        "preservation": tissue_row["Preservation"],
        "tissue_alias": tissue_row["Tissue_alias"],
        "analyte": analyte,
        "platform_class": PLATFORM_CLASS[plat_code],
        "platform_full": lookups["platform"][plat_code],
        "assay": lookups["assay"][assay_code],
        "fiber_seq": assay_code == FIBERSEQ_ASSAY,
        "center": center,
        "file_id": file_id,
    }


def custom_row(cram, reference, dsa, sample, donor, alias, platform, fiber, h1, h2):
    """(manifest row, decode row) for a non-SMaHT input described by its columns."""
    if platform not in PLATFORM_FULL:
        raise ValueError(
            f"Sample {sample!r}: platform {platform!r} not in {sorted(PLATFORM_FULL)}"
        )
    if fiber not in ("true", "false"):
        raise ValueError(f"Sample {sample!r}: fiber-seq must be true/false, got {fiber!r}")
    if len(sample.split("-")) < 2:
        raise ValueError(
            f"Sample {sample!r} must be '<donor>-<tissue>[-...]'; stage 2 takes the "
            f"tissue from the 2nd dash-delimited field"
        )
    manifest = {
        "sample": sample,
        "dsa": dsa,
        "bam": cram,
        "h1_tag": h1,
        "h2_tag": h2,
        "platform": platform,
        "fiber-seq": fiber,
    }
    decode = dict.fromkeys(DECODE_COLUMNS, "NA")
    decode.update(
        sample=sample,
        donor=donor,
        tissue_alias=alias,
        platform=PLATFORM_FULL[platform],
        assay="Fiber-seq" if fiber == "true" else "NA",
        reference=reference,
        dsa=dsa,
        cram=cram,
    )
    return manifest, decode


def build_rows(input_tsv, lookups):
    """Parse the input TSV and decode each row.

    Returns (manifest rows, decode rows, the single reference, set of output_dirs).
    """
    manifest_rows = []
    decode_rows = []
    references = set()
    output_dirs = set()

    # Plain split, not pandas: rows are ragged (4 or 11) and pandas reads "NA" as NaN.
    with open(input_tsv) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]

    for fields in rows:
        if len(fields) not in (4, 11):
            raise ValueError(
                f"Input row has {len(fields)} columns, expected 4 (SMaHT) or 11 "
                f"(non-SMaHT; see module docstring): {fields}"
            )
        cram, reference, dsa, outdir = fields[:4]
        if reference != "NA":
            references.add(reference)
        output_dirs.add(outdir)
        if len(fields) == 11:
            m, d = custom_row(cram, reference, dsa, *fields[4:])
            manifest_rows.append(m)
            decode_rows.append(d)
            continue

        sample, aligner = sample_name_from_cram(cram)
        meta = decode_sample(sample, lookups)

        manifest_rows.append(
            {
                "sample": sample,
                "dsa": dsa,
                "bam": cram,
                "h1_tag": "haplotype1",
                "h2_tag": "haplotype2",
                "platform": meta["platform_class"],
                "fiber-seq": "true" if meta["fiber_seq"] else "false",
            }
        )
        decode_rows.append(
            {
                "sample": sample,
                "donor": meta["donor"],
                "demographic": meta["demographic"],
                "tissue": meta["tissue"],
                "preservation": meta["preservation"],
                "tissue_alias": meta["tissue_alias"],
                "analyte": meta["analyte"],
                "platform": meta["platform_full"],
                "assay": meta["assay"],
                "center": meta["center"],
                "file_id": meta["file_id"],
                "aligner": aligner,
                "reference": reference,
                "dsa": dsa,
                "cram": cram,
            }
        )

    if len(references) > 1:
        raise ValueError(
            f"Input rows reference multiple hg38 references: {sorted(references)}. "
            f"The pipeline `cram_reference` is a single global value."
        )

    # One decode row per sample: stage 2 resolves each row to the sample's single
    # result CRAM, so repeated rows would merge that CRAM with itself.
    by_sample = {}
    for d in decode_rows:
        if d["sample"] in by_sample:
            by_sample[d["sample"]]["cram"] += "," + d["cram"]
        else:
            by_sample[d["sample"]] = d

    reference = references.pop() if references else None
    return manifest_rows, list(by_sample.values()), reference, output_dirs


def main(
    input_tsv: Path,
    *,
    manifest: Path = Path("manifest.tbl"),
    decode: Path = Path("decode.tsv"),
    config: Path = Path("config.yaml"),
    merge_config: Optional[Path] = None,
    lookup_dir: Optional[Path] = None,
    verbose: int = 0,
):
    """
    Generate a DSA-phasing manifest.tbl, a decoded metadata table and a stage-1
    config.yaml from a 4-column SMaHT CRAM TSV (CRAM, hg38_ref, DSA, output_dir).

    :param input_tsv: 4-column tab-separated input (no header)
    :param manifest: Output path for the pipeline manifest.tbl
    :param decode: Output path for the human-readable decoded metadata table
    :param config: Output path for the stage-1 config.yaml (manifest path is
        written as given, so pass it relative to where snakemake runs)
    :param merge_config: Optional output path for the stage-2 (merge-tissue)
        config; needs one donor and one output_dir across all input rows
    :param lookup_dir: Directory holding the lookup tables (defaults to bundled)
    :param verbose: Set the logging level of the function
    """
    logging.basicConfig(
        format="[%(levelname)s][Time elapsed (ms) %(relativeCreated)d]: %(message)s"
    )
    logging.getLogger().setLevel(10 * (3 - verbose))

    lookups = load_lookups(lookup_dir or LOOKUP_DIR)
    manifest_rows, decode_rows, reference, output_dirs = build_rows(
        input_tsv, lookups
    )
    donors = {r["donor"] for r in decode_rows}
    if merge_config is not None and (len(donors) != 1 or len(output_dirs) != 1):
        raise ValueError(
            f"--merge-config needs one donor and one output_dir (merge-tissue.smk "
            f"runs per donor+platform); got donors {sorted(donors)}, "
            f"output_dirs {sorted(output_dirs)}"
        )

    pd.DataFrame(manifest_rows, columns=MANIFEST_COLUMNS).to_csv(
        manifest, sep="\t", index=False
    )
    pd.DataFrame(decode_rows, columns=DECODE_COLUMNS).to_csv(
        decode, sep="\t", index=False
    )

    # Mirrors the hand-written config/config_<donor>_<platform>.yaml files.
    lines = [
        f"manifest: {manifest}",
        "set-sm: true # change the sample names in the bam header to match the manifest",
    ]
    if any(r["platform"] == "ont" for r in manifest_rows):
        lines.append('mm2_preset: "lr:hqae"')  # common.smk's ONT default is lr:hq
    lines += [
        "min_mapq: 1",
        "reset_mapq: 60",
        "reset_mapq_before: false",
    ]
    if reference is not None:  # None when every input is an unaligned BAM (ref NA)
        lines.append(
            f"cram_reference: {reference} # reference the input CRAMs were aligned to;"
            " needed to decode CRAM -> FASTQ"
        )
    config.write_text("\n".join(lines) + "\n")

    if merge_config is not None:
        merge_config.write_text(
            f"# Stage-2 (per-tissue merge + mosdepth + mCG) config for {donors.pop()}.\n"
            f"# Run: pixi run snakemake --snakefile workflow/merge-tissue.smk \\\n"
            f"#        --configfile {merge_config} --profile profiles/slurm-executor\n"
            f"decode: {decode}\n"
            f"output_dir: {output_dirs.pop()}\n"
            "results_dir: results\n"
            "delete_originals: false\n"
            "threads: 40\n"
        )
        print(f"Wrote stage-2 config to {merge_config}.", file=sys.stderr)

    print(
        f"Wrote {len(manifest_rows)} samples to {manifest} and {decode}; "
        f"config to {config}.",
        file=sys.stderr,
    )

    return 0


if __name__ == "__main__":
    defopt.run(main, show_types=True, version="0.0.1")
