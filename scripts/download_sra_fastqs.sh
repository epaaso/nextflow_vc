#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  download_sra_fastqs.sh --runs <runs.txt> --outdir <dir> [--jobs N] [--force] [--keep-temp] [--verbose]
  download_sra_fastqs.sh --execution-failures <failures.tsv> --outdir <dir> [--jobs N] [--force] [--keep-temp] [--verbose]

What it does:
  - Downloads FASTQ files from SRA using fasterq-dump
  - Automatically detects and handles both paired-end and single-end data
  - Compresses with pigz (parallel gzip) if available, otherwise gzip
  - Supports parallel downloads with --jobs
  - Validates gzip integrity after compression

Requirements:
  - sra-tools (fasterq-dump, prefetch)
  - pigz (optional, for faster compression)

Options:
  --runs <file>               Text file with one run accession per line
  --execution-failures <file> TSV file with run accessions in column 3
  --outdir <dir>              Output directory for FASTQ files
  --jobs N                    Number of parallel downloads (default: 2)
  --force                     Re-download even if files exist
  --keep-temp                 Keep SRA cache files in ncbi/public/sra
  --verbose                   Print detailed progress

Examples:
  # Download from a list of run accessions
  ./download_sra_fastqs.sh --runs err_runs.txt --outdir /datos/migccl/ancestry_refs/PimaHGDP --jobs 2

  # Download from execution failures TSV
  ./download_sra_fastqs.sh --execution-failures results/execution_failures.tsv --outdir /datos/migccl/ancestry_refs/PimaHGDP --jobs 2
EOF
}

RUNS_FILE=""
FAILURES_FILE=""
OUTDIR=""
JOBS=2
FORCE=0
KEEP_TEMP=0
VERBOSE=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --runs)
      RUNS_FILE="$2"; shift 2;;
    --execution-failures)
      FAILURES_FILE="$2"; shift 2;;
    --outdir)
      OUTDIR="$2"; shift 2;;
    --jobs)
      JOBS="$2"; shift 2;;
    --force)
      FORCE=1; shift;;
    --keep-temp)
      KEEP_TEMP=1; shift;;
    --verbose)
      VERBOSE=1; shift;;
    -h|--help)
      usage; exit 0;;
    *)
      echo "Unknown arg: $1" >&2
      usage
      exit 2
      ;;
  esac
done

if [[ -z "$RUNS_FILE" && -z "$FAILURES_FILE" ]]; then
  echo "Error: Provide either --runs or --execution-failures" >&2
  usage
  exit 2
fi

if [[ -n "$RUNS_FILE" && -n "$FAILURES_FILE" ]]; then
  echo "Error: Provide only one of --runs or --execution-failures" >&2
  usage
  exit 2
fi

if [[ -z "$OUTDIR" ]]; then
  echo "Error: --outdir is required" >&2
  usage
  exit 2
fi

# Check for required tools
if ! command -v fasterq-dump &>/dev/null; then
  echo "Error: fasterq-dump not found. Install sra-tools." >&2
  exit 2
fi

# Check if pigz is available for faster compression
if command -v pigz &>/dev/null; then
  GZIP_CMD="pigz -p 2"
  [[ "$VERBOSE" -eq 1 ]] && echo "Using pigz for compression" >&2
else
  GZIP_CMD="gzip"
  [[ "$VERBOSE" -eq 1 ]] && echo "Using gzip for compression (install pigz for faster compression)" >&2
fi

mkdir -p "$OUTDIR/fastq" "$OUTDIR/meta"

# Extract run accessions
RUNS_LIST="$OUTDIR/meta/sra_runs_to_download.txt"
: > "$RUNS_LIST"

if [[ -n "$FAILURES_FILE" ]]; then
  if [[ ! -f "$FAILURES_FILE" ]]; then
    echo "Error: Failures file not found: $FAILURES_FILE" >&2
    exit 2
  fi
  # Extract column 3 (run accession), skip empty lines
  awk -F'\t' 'NF>=3 && $3!="" {print $3}' "$FAILURES_FILE" | sort -u > "$RUNS_LIST"
else
  if [[ ! -f "$RUNS_FILE" ]]; then
    echo "Error: Runs file not found: $RUNS_FILE" >&2
    exit 2
  fi
  # Clean up runs (remove whitespace, skip empty)
  while IFS= read -r run; do
    run="${run//$'\r'/}"
    run="$(echo "$run" | xargs)"  # trim whitespace
    [[ -n "$run" ]] && echo "$run"
  done < "$RUNS_FILE" | sort -u > "$RUNS_LIST"
fi

TOTAL_RUNS=$(wc -l < "$RUNS_LIST" | tr -d ' ')
if [[ "$TOTAL_RUNS" -eq 0 ]]; then
  echo "Error: No runs to download" >&2
  exit 2
fi

echo "Found $TOTAL_RUNS run(s) to download" >&2
if [[ "$VERBOSE" -eq 1 ]]; then
  cat "$RUNS_LIST" >&2
fi

# Function to download and process a single run
download_run() {
  local run="$1"
  local outdir="$2"
  local force="$3"
  local keep_temp="$4"
  local verbose="$5"
  local gzip_cmd="$6"
  local idx="$7"
  local total="$8"

  local fastq_dir="$outdir/fastq"
  local temp_dir="$outdir/temp_sra_$$_${idx}"

  # Check if files already exist (handle both paired-end and single-end)
  local r1="$fastq_dir/${run}_1.fastq.gz"
  local r2="$fastq_dir/${run}_2.fastq.gz"
  local single="$fastq_dir/${run}.fastq.gz"

  if [[ "$force" -eq 0 ]]; then
    # Check for paired-end
    if [[ -f "$r1" ]] && gzip -t "$r1" 2>/dev/null; then
      if [[ -f "$r2" ]] && gzip -t "$r2" 2>/dev/null; then
        echo "[$idx/$total] SKIP $run (paired-end files exist and valid)" >&2
        return 0
      fi
    fi
    # Check for single-end
    if [[ -f "$single" ]] && gzip -t "$single" 2>/dev/null; then
      echo "[$idx/$total] SKIP $run (single-end file exists and valid)" >&2
      return 0
    fi
  fi

  echo "[$idx/$total] DOWNLOAD $run" >&2

  mkdir -p "$temp_dir"
  cd "$temp_dir"

  # Use prefetch for better reliability, then fasterq-dump
  if [[ "$verbose" -eq 1 ]]; then
    echo "  Prefetching $run..." >&2
    prefetch --max-size 100G "$run" 2>&1 | sed 's/^/    /'
    echo "  Converting to FASTQ..." >&2
    fasterq-dump --split-files --progress "$run" 2>&1 | sed 's/^/    /'
  else
    prefetch --max-size 100G "$run" >/dev/null 2>&1
    fasterq-dump --split-files "$run" >/dev/null 2>&1
  fi

  # Compress FASTQ files
  for fq in "${run}"*.fastq; do
    if [[ -f "$fq" ]]; then
      if [[ "$verbose" -eq 1 ]]; then
        echo "  Compressing $fq..." >&2
      fi
      $gzip_cmd "$fq"
    fi
  done

  # Move compressed files to output directory
  local file_count=0
  for fqgz in "${run}"*.fastq.gz; do
    if [[ -f "$fqgz" ]]; then
      local dest="$fastq_dir/$(basename "$fqgz")"
      mv "$fqgz" "$dest"

      # Validate gzip
      if ! gzip -t "$dest" 2>/dev/null; then
        echo "  ERROR: Corrupted file $dest" >&2
        rm -f "$dest"
        cd /
        rm -rf "$temp_dir"
        return 1
      fi

      file_count=$((file_count + 1))

      if [[ "$verbose" -eq 1 ]]; then
        echo "  Saved: $dest" >&2
      fi
    fi
  done

  # Determine if paired-end or single-end
  local layout="unknown"
  if [[ "$file_count" -eq 2 ]]; then
    layout="paired-end"
  elif [[ "$file_count" -eq 1 ]]; then
    layout="single-end"
  fi

  # Cleanup
  cd /
  rm -rf "$temp_dir"

  # Remove SRA cache unless --keep-temp
  if [[ "$keep_temp" -eq 0 ]]; then
    local sra_cache="$HOME/ncbi/public/sra/${run}.sra"
    if [[ -f "$sra_cache" ]]; then
      rm -f "$sra_cache"
    fi
  fi

  if [[ "$file_count" -gt 0 ]]; then
    echo "[$idx/$total] COMPLETE $run ($layout, $file_count file(s))" >&2
  else
    echo "[$idx/$total] WARNING $run (no FASTQ files generated)" >&2
    return 1
  fi

  return 0
}

export -f download_run

# Download runs in parallel
echo "Downloading $TOTAL_RUNS run(s) with $JOBS parallel jobs..." >&2
echo "Output directory: $OUTDIR/fastq" >&2

nl -ba "$RUNS_LIST" \
  | xargs -P "$JOBS" -I {} bash -c '
    line="$1"
    outdir="$2"
    force="$3"
    keep_temp="$4"
    verbose="$5"
    gzip_cmd="$6"
    total="$7"

    IFS=$'"'"'\t'"'"' read -r idx run <<< "$line"
    download_run "$run" "$outdir" "$force" "$keep_temp" "$verbose" "$gzip_cmd" "$idx" "$total"
  ' _ {} "$OUTDIR" "$FORCE" "$KEEP_TEMP" "$VERBOSE" "$GZIP_CMD" "$TOTAL_RUNS"

echo "" >&2
echo "Done! FASTQ files saved to: $OUTDIR/fastq" >&2
echo "" >&2
echo "Summary:" >&2
echo "  Total runs requested: $TOTAL_RUNS" >&2
echo "  FASTQ files created:  $(ls -1 "$OUTDIR/fastq"/*.fastq.gz 2>/dev/null | wc -l)" >&2
echo "" >&2

# Verify which runs completed successfully
echo "Verifying downloads..." >&2
FAILED_RUNS=()
while IFS= read -r run; do
  run="$(echo "$run" | xargs)"
  [[ -z "$run" ]] && continue

  # Check for paired-end files
  r1="$OUTDIR/fastq/${run}_1.fastq.gz"
  r2="$OUTDIR/fastq/${run}_2.fastq.gz"
  single="$OUTDIR/fastq/${run}.fastq.gz"

  has_paired=0
  has_single=0

  if [[ -f "$r1" ]] && gzip -t "$r1" 2>/dev/null; then
    if [[ -f "$r2" ]] && gzip -t "$r2" 2>/dev/null; then
      has_paired=1
    fi
  fi

  if [[ -f "$single" ]] && gzip -t "$single" 2>/dev/null; then
    has_single=1
  fi

  if [[ "$has_paired" -eq 0 ]] && [[ "$has_single" -eq 0 ]]; then
    FAILED_RUNS+=("$run")
  fi
done < "$RUNS_LIST"

if [[ "${#FAILED_RUNS[@]}" -gt 0 ]]; then
  echo "" >&2
  echo "WARNING: ${#FAILED_RUNS[@]} run(s) failed or incomplete:" >&2
  for run in "${FAILED_RUNS[@]}"; do
    echo "  - $run" >&2
  done
  echo "" >&2
  echo "Check the output above for error messages" >&2
else
  echo "All runs completed successfully!" >&2
fi
