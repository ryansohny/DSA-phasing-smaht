# DSA-phasing-smaht

[![Snakemake](https://img.shields.io/badge/snakemake-≥9.0.0-brightgreen.svg)](https://snakemake.github.io)

A Snakemake workflow for phasing long reads as well short reads using Donor-Specific genome Assemblies (DSAs). Reads are aligned to a per-sample DSA and assigned to haplotypes based on contig name tags, producing phased CRAM files with embedded epigenomic annotations (FIRE, nucleosome calls). The codes are largely based on the original [DSA-phasing workflow](https://github.com/vollgerlab/DSA-phasing)

## Features

- **Multi-sample / multi-BAM**: process many samples in one run via a manifest file
- **PacBio and ONT**: automatic per-sample detection of sequencing technology
- **Haplotype tagging**: reads tagged with `HP` (haplotype) and `oh` (original haplotype before MAPQ filtering)
- **Epigenomic annotations**: fibertools-rs FIRE calling; ONT modkit base modification calling + nucleosome detection
- **Optional shared-reference realignment**: realign DSA-phased reads to a common reference for cross-sample comparison

## Note for the Users (last updated: 08-18-2026)
- For the alignment of the PacBio HiFi long-read sequencing data (Standard PacBio or Fiber-seq) and ONT (Standard ONT or UL-ONT) to their own genome of origin (i.e., DSA), we use mimimap2 with `--preset lr:hqae`

## Quick start

### Prerequisites

Install [pixi](https://pixi.sh) (handles all Snakemake and tool dependencies):

```bash
curl -fsSL https://pixi.sh/install.sh | bash
```

### Installation

```bash
git clone https://github.com/ryansohny/DSA-phasing-smaht.git
cd DSA-phasing-smaht
pixi install
```

### Run the test

```bash
pixi run test
```

### Run on your data

#### Recommended: generate the manifest and configs with `make-manifest.py`

**1. Write an input TSV** (tab-separated, no header, one line per BAM/CRAM), e.g. `config/input_<NAME>.tsv`.

SMaHT CRAMs need 4 columns (sample, tissue, platform and Fiber-seq status are decoded from the file name):

```
<cram>	<hg38_ref>	<DSA.fa>	<output_dir>
```

Other BAMs (e.g. raw PacBio `m84270_...hifi_reads.bam`) need 11 columns:

```
<bam>	NA	<ref.fa>	<output_dir>	<donor>-<tissue>	<donor>	<tissue>	pacbio|ont|illumina	true|false	<h1_tag>	<h2_tag>
```

- Rows with the same sample name become one sample; stage 1 merges their BAMs.
- `output_dir` is where stage 2 writes its outputs, so use the same value on every row.
- `NA` in column 2 is fine for unaligned BAMs.
- Check that `h1_tag`/`h2_tag` really appear in the reference's contig names
  (`cut -f1 ref.fa.fai | head`). If they don't, no read gets an `HP` tag, and there's no error.

**2. Generate the manifest, the decode table and both configs.** This needs a Python with `pandas` and `defopt`, e.g. the workflow env:

```bash
python workflow/scripts/make-manifest.py config/input_<NAME>.tsv \
  --manifest      config/manifest_<NAME>.tbl \
  --decode        <NAME>_decode.tsv \
  --config        config/config_<NAME>.yaml \
  --merge-config  config/config_<NAME>_merge.yaml
```

- Leave out `--merge-config` when the input has more than one donor: stage 2 runs one donor at a time.
- Look over the generated files before running, especially the `fiber-seq` column and `output_dir`.
- The configs come with `min_mapq: 1`, `reset_mapq: 60`, `reset_mapq_before: false` and `threads: 40`.
  To change them, edit the YAML afterwards. Re-running `make-manifest.py` overwrites the YAML without asking.

**3. Run stage 1** (dry run first):

```bash
pixi run snakemake -n --configfile config/config_<NAME>.yaml --profile profiles/slurm-executor
pixi run snakemake    --configfile config/config_<NAME>.yaml --profile profiles/slurm-executor
```

If a PacBio `fiber-seq=true` input is rejected at startup, it has no m6A calls yet (older
Revio cells). Run `sbatch predict_m6a.sh <bam>` on it, then point the manifest at the `.m6a.bam` it writes.

**4. Run stage 2** once stage 1 has finished. See [Stage 2](#stage-2-per-tissue-merge--coverage--mcg) for details.

```bash
pixi run snakemake -n --snakefile workflow/merge-tissue.smk --configfile config/config_<NAME>_merge.yaml --profile profiles/slurm-executor
pixi run snakemake    --snakefile workflow/merge-tissue.smk --configfile config/config_<NAME>_merge.yaml --profile profiles/slurm-executor
```

#### Or write the manifest and config by hand

1. Create a config file (see [config/README.md](config/README.md) for all options):

```yaml
manifest: "path/to/manifest.tbl"
```

2. Create a manifest file (tab-separated):

```
sample	dsa	bam	h1_tag	h2_tag	platform	fiber-seq
sample1	/path/to/sample1.dsa.fa	/path/to/sample1.bam	hap1	hap2	pacbio	true
sample2	/path/to/sample2.dsa.fa	/path/to/s2_a.bam,/path/to/s2_b.bam	h1	h2	ont	true
sample3	/path/to/sample3.dsa.fa	/path/to/sample3.bam	hap1	hap2	illumina	false
```

| Column | Description |
|---|---|
| `sample` | Unique sample identifier |
| `dsa` | Path to the donor-specific assembly FASTA |
| `bam` | Input BAM/CRAM path(s), comma-separated for multiple files |
| `h1_tag` | Substring in DSA contig names identifying haplotype 1 (`NA` defaults to `h1`) |
| `h2_tag` | Substring in DSA contig names identifying haplotype 2 (`NA` defaults to `h2`) |
| `platform` | One of `pacbio`, `ont`, `illumina` — drives the aligner choice |
| `fiber-seq` | `true` or `false` — drives the modkit/FIRE branch. `illumina + fiber-seq=true` is rejected. |

3. Run:

```bash
pixi run snakemake --configfile config/config.yaml -j 64
```

Or with SLURM:

```bash
pixi run snakemake --configfile config/config.yaml --profile profiles/slurm-executor
```

## Workflow overview

```
BAM/CRAM(s) per sample
|
+-- long-read -> extract_fastq -> align (minimap2 -> DSA) ------+
+-- illumina  ------------------> align_illumina (bwa -> DSA) --+
                                                                |
                                                       haplotag_and_sort
                                                                |
                                                                +-- fiber-seq -> (modkit if ONT) -> fire -+
                                                                +-- non-fiber-seq ------------------------+
                                                                                                          |
                                                                                                     merge_sample
                                                                                                          |
                                                                                                          +-- fiber-seq -> qc_fiberseq (ft validate + ft qc)
                                                                                                          +-- long-read non-fs -> qc_longread_nofs (samtools stats)
                                                                                                          +-- illumina -> qc_illumina (stats + flagstat)
```

## Outputs

All outputs are written to `results/`:

| File | Description |
|---|---|
| `{sample}.dsa.cram` | Phased CRAM aligned to the DSA with HP tags and FIRE annotations |
| `{sample}.qc.tbl.gz` | fibertools QC table |
| `{sample}.shared.ref.cram` | (Optional) Realigned to the shared reference |

## Configuration

See [config/README.md](config/README.md) for the full list of configuration options.

## Disclaimer

The repository is entirely based on the [Mitchell's DSA-phasing repository](https://github.com/vollgerlab/DSA-phasing), and re-written with the help of Claude code (Opus-4.6,-4.7 and -4.8)

## Citation

If you use this workflow, please cite this repository:

> Sohn, M-H DSA-phasing. https://github.com/ryansohny/DSA-phasing-smaht

## Stage 2: per-tissue merge + coverage + mCG

After the phasing pipeline produces per-sample DSA CRAMs in `results/`, a second
workflow groups them by tissue, merges (single-member groups are copied), runs
mosdepth coverage (PacBio + ONT) and pb-CpG-tools mCG extraction (PacBio only),
and writes to a required `output_dir`. Grouping comes from the `decode.tsv`
produced by `make-manifest.py`; one donor + one platform per run.

```bash
# dry run
pixi run snakemake -n --snakefile workflow/merge-tissue.smk \
  --configfile config/config_merge.example.yaml

# submit (one SLURM job per tissue)
pixi run snakemake --snakefile workflow/merge-tissue.smk \
  --configfile config/config_merge.example.yaml --profile profiles/slurm-executor

# reclaim space after inspecting outputs (deletes consumed per-sample CRAMs)
pixi run snakemake --snakefile workflow/merge-tissue.smk \
  --configfile config/config_merge.example.yaml \
  --config delete_originals=true --profile profiles/slurm-executor
```

Re-running is safe: if a tissue's merged CRAM is already in `output_dir`, that
tissue is skipped, even if its per-sample CRAMs have since been deleted.
