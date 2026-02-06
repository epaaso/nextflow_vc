# FASTQ to VCF (per-run align, merge, call)

This pipeline runs FastQC on each sequencing run, aligns each run separately to hg38, merges BAMs per sample, and calls variants once per sample.

## Inputs

- `--fastq_manifest` (TSV) with three columns: `sample_id`, `run_id`, `fastq_path_or_url`.
- `--fastq_dir` (optional) local directory containing FASTQ files. If not set, it is inferred as `<manifest_dir>/../fastq`.
- `--ref_fasta` hg38 reference FASTA (uncompressed).
- `--outdir` output directory (default: `results`).
- `--sample_id` (optional) comma/space-separated list to subset samples (e.g., `HGDP00458,HGDP00460`).
- `--skipCheckFastq` (optional) set to `true` to skip the FASTQ integrity check step.
- `--skipFastqc` (optional) set to `true` to skip FastQC steps.
- `--dumpFastqRuns` (optional) set to `true` to write debug tables of which FASTQs were accepted or skipped.
- `--requireAllAlignments` (optional) set to `true` to fail the run if any sample is missing aligned runs (default: true).
- `--reuseAlignments` (optional) set to `true` to reuse previously published per-run BAMs in `results/align` (default: true).
- Tool overrides (optional): `--bwa`, `--samtools`, `--bcftools`, `--fastqc`.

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
- `results/missing_fastqs.tsv` lists FASTQs referenced in the manifest that could not be resolved or found
- `results/bad_fastqs.tsv` lists FASTQs that failed integrity checks
- `results/execution_failures.tsv` lists per-run alignment failures
- `results/missing_alignments.tsv` lists samples with missing aligned runs

## Notes

- Paired-end reads are required. Files without read markers (e.g., `_1`/`_2` or `_R1`/`_R2`) will fail with a clear error.
- BAM outputs are published as symlinks to avoid extra disk usage.
- The first run will build `bwa-mem2` indexes and a `samtools` FASTA index for hg38 inside the Nextflow work directory; this step can take a while. Use `-resume` for subsequent runs.

## Download helper

To build the manifest/FASTQ cache, you can use the helper script in `nextflow_admix_structure/scripts/download_hgdp_fastqs.sh`.

Examples:

```bash
# From sample IDs (HGDP*), as before
./nextflow_admix_structure/scripts/download_hgdp_fastqs.sh \
  --samples nextflow_admix_structure/inputs/biaka_hgdp.samples.txt \
  --outdir /datos/migccl/ancestry_refs/BiakaHGDP \
  --download --jobs 4 --use-existing-urls --ftp

# From run accessions (ERR*), new
printf "ERR757835\nERR757836\n" > /tmp/err_runs.txt
./nextflow_admix_structure/scripts/download_hgdp_fastqs.sh \
  --fastqs /tmp/err_runs.txt \
  --outdir /datos/migccl/ancestry_refs/PimaHGDP \
  --download --jobs 2 --use-existing-urls --ftp
```
