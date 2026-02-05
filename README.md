# FASTQ to VCF (per-run align, merge, call)

This pipeline runs FastQC on each sequencing run, aligns each run separately to hg38, merges BAMs per sample, and calls variants once per sample.

## Inputs

- `--fastq_manifest` (TSV) with three columns: `sample_id`, `run_id`, `fastq_path_or_url`.
- `--fastq_dir` (optional) local directory containing FASTQ files. If not set, it is inferred as `<manifest_dir>/../fastq`.
- `--ref_fasta` hg38 reference FASTA (uncompressed).
- `--skipFastqc` (optional) set to `true` to skip FastQC steps.
- `--dumpFastqRuns` (optional) set to `true` to write debug tables of which FASTQs were accepted or skipped.
- `--requireAllAlignments` (optional) set to `true` to fail the run if any sample is missing aligned runs (default: true).

The manifest can contain URLs (ftp/http). The pipeline maps the URL basename to a local file under `--fastq_dir`.

## Defaults (aligned to current data layout)

- `--fastq_manifest /datos/migccl/ancestry_refs/BiakaHGDP/meta/fastq_manifest.tsv`
- `--ref_fasta /datos/migccl/exposoma_fusion/fastqs/arriba_refs/GRCh38.primary_assembly.genome.fa`

## Run (example single-sample test)

```bash
nextflow run main.nf \
  --sample_id HGDP00458 \
  --fastq_manifest /datos/migccl/ancestry_refs/BiakaHGDP/meta/fastq_manifest.tsv
```

## Outputs

- `results/fastqc/` per-run FastQC reports
- `results/align/` per-run BAMs
- `results/merged/` per-sample merged BAMs
- `results/vcfs/` per-sample VCFs
- Debug (when `--dumpFastqRuns true`): `results/debug_manifest_resolved.tsv`, `results/debug_manifest_valid.tsv`, `results/debug_fastq_runs_ok.tsv`, `results/debug_fastq_runs_skipped.tsv`
- `results/missing_alignments.tsv` lists samples with missing aligned runs

## Notes

- Paired-end reads are required. Files without read markers (e.g., `_1`/`_2` or `_R1`/`_R2`) will fail with a clear error.
- BAM outputs are published as symlinks to avoid extra disk usage.
- The first run will build `bwa-mem2` indexes and a `samtools` FASTA index for hg38 inside the Nextflow work directory; this step can take a while. Use `-resume` for subsequent runs.
