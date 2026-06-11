nextflow.enable.dsl=2

/*
 * Pipeline: FASTQ -> VCF (QC, per-run align, merge, call variants)
 *
 * Manifest format (TSV):
 *   sample_id\trun_id\tfastq_path_or_url
 */

params.fastq_manifest = "/datos/migccl/ancestry_refs/BiakaHGDP/meta/fastq_manifest.tsv"
params.fastq_dir = null
params.ref_fasta = "/datos/migccl/arriba_refs/GRCh38.primary_assembly.genome.fa"
params.outdir = "results"
params.sample_id = null
params.bwa = "bwa-mem2"
params.samtools = "samtools"
params.bcftools = "bcftools"
params.fastqc = "fastqc"
params.skipCheckFastq = false
params.skipFastqc = false
params.dumpFastqRuns = false
params.requireAllAlignments = true
params.reuseAlignments = true

// Accept common CLI spellings for skipFastqc (e.g., --skip-fast-qc) without reassigning params
def skipFastqc = params.skipFastqc
if (params.containsKey('skipFastQc')) {
    skipFastqc = params['skipFastQc']
}
if (params.containsKey('skip_fast_qc')) {
    skipFastqc = params['skip_fast_qc']
}

// Infer read number (1/2) from common FASTQ naming conventions.
def inferReadNumber(String filename) {
    def lower = filename.toLowerCase()
    def noext = lower.replaceAll(/\.f(?:ast)?q(\.gz)?$/, '')
    if (noext =~ /(^|[_\.-])r1([_\.-]|$)/) return 1
    if (noext =~ /(^|[_\.-])r2([_\.-]|$)/) return 2
    if (noext =~ /(^|[_\.-])1([_\.-]|$)/) return 1
    if (noext =~ /(^|[_\.-])2([_\.-]|$)/) return 2
    return null
}

def resolveFastqPath(String value, String fastqDir) {
    def trimmed = value?.trim()
    if (!trimmed) return null
    if (trimmed.startsWith("ftp://") || trimmed.startsWith("http://") || trimmed.startsWith("https://")) {
        def fname = trimmed.tokenize('/')[-1]
        return file("${fastqDir}/${fname}")
    }
    if (trimmed.startsWith("/")) {
        return file(trimmed)
    }
    return file("${fastqDir}/${trimmed}")
}

// Resolve an existing file (or symlink target) to a real path with non-zero size.
def resolveRealFileRef(def f) {
    try {
        def p = (f instanceof java.nio.file.Path) ? f : f.toPath()
        if (!java.nio.file.Files.exists(p)) return null
        def real = p.toRealPath()
        if (!java.nio.file.Files.isRegularFile(real)) return null
        if (java.nio.file.Files.size(real) <= 0) return null
        return real
    } catch (Exception e) {
        return null
    }
}

def resolveOutdirPath(def outdirValue) {
    def out = outdirValue?.toString() ?: "results"
    if (out.startsWith("/")) return out
    return "${workflow.launchDir}/${out}"
}

def unwrapSingleValue(def value) {
    def current = value
    while (current instanceof Collection && !(current instanceof CharSequence)) {
        if (current.size() != 1) return current
        current = current[0]
    }
    return current
}

workflow {
    def manifestFile = file(params.fastq_manifest)
    if (!manifestFile.exists()) {
        error "fastq_manifest not found: ${manifestFile}"
    }
    def fastqDir = params.fastq_dir ?: manifestFile.parent.parent.resolve("fastq").toString()
    if (!file(fastqDir).exists()) {
        error "fastq_dir not found: ${fastqDir}"
    }

    def refFasta = file(params.ref_fasta)
    if (!refFasta.exists()) {
        error "ref_fasta not found: ${refFasta}"
    }

    // Keep per-run failure artifacts scoped to the current execution.
    def failureDir = file("${resolveOutdirPath(params.outdir)}/_failure_records")
    if (failureDir.exists()) {
        failureDir.deleteDir()
    }
    failureDir.mkdirs()

    def sampleFilter = params.sample_id ? params.sample_id.toString().split(/[, ]+/).findAll { it } : []
    def parsedRows = manifestFile.readLines()
        .collect { line -> line.toString().trim() }
        .findAll { line -> line }
        .collect { line ->
            def commented = line.startsWith("#")
            def cleaned = commented ? line.replaceFirst(/^#\s*/, "") : line
            def parts = cleaned.split(/\t/)
            if (parts.size() < 3) {
                error "fastq_manifest requires 3 columns: sample_id<TAB>run_id<TAB>fastq_path_or_url"
            }
            def sample = parts[0].trim()
            def run = parts[1].trim()
            def url = parts[2].trim()
            tuple(sample, run, url, commented)
        }

    def manifestRows = parsedRows.findAll { row -> row[3] == false }.collect { row -> tuple(row[0], row[1], row[2]) }
    def commentedRows = parsedRows.findAll { row -> row[3] == true }.collect { row -> tuple(row[0], row[1], row[2]) }

    if (sampleFilter) {
        def selected = manifestRows.findAll { row -> sampleFilter.contains(row[0].toString().trim()) }
        if (!selected) {
            def commentedSelected = commentedRows.findAll { row -> sampleFilter.contains(row[0].toString().trim()) }
            if (commentedSelected) {
                log.warn "Using commented manifest rows for --sample_id ${sampleFilter.join(',')}"
                manifestRows = commentedSelected
            } else {
                error "No rows matched --sample_id ${sampleFilter.join(',')}"
            }
        } else {
            manifestRows = selected
        }
    }

    def missingFastqs = []
    def badFastqs = []
    def manifestResolved = manifestRows.collect { sample, run, url ->
        def fq = resolveFastqPath(url, fastqDir)
        if (fq == null) {
            missingFastqs << "UNRESOLVED\t${sample}\t${run}\t${url}"
            return null
        }
        if (!fq.exists()) {
            missingFastqs << "${fq}\t${sample}\t${run}\t${url}"
            return null
        }
        tuple(sample, run, fq)
    }.findAll { it != null }

    if (missingFastqs) {
        def outDirFile = file(params.outdir)
        outDirFile.mkdirs()
        def missingFile = outDirFile.resolve("missing_fastqs.tsv")
        missingFile.text = "resolved_path\tsample_id\trun_id\tfastq_manifest_value\n" + missingFastqs.join("\n") + "\n"
        log.warn "Missing fastqs listed in: ${missingFile}"
    }

    def manifestValid = Channel.empty()
    // Pre-calculate expected file counts per sample/run to enable streaming groupTuple
    def sampleCounts = manifestResolved.countBy { it[0] }
    def runCounts = manifestResolved.countBy { "${it[0]}:${it[1]}" }

    if (params.skipCheckFastq) {
         log.info "Skipping FASTQ check step"
         manifestValid = Channel.fromList(manifestResolved)
    } else {
        def checkResults = CHECK_FASTQ(Channel.fromList(manifestResolved))
            .map { sample, run, fq, statusFile ->
                tuple(sample, run, fq, statusFile.text.trim())
            }

        // Log bad entries to file (async)
        checkResults
            .filter { it[3] != "OK" }
            .collectFile(name: "bad_fastqs.tsv", storeDir: params.outdir, newLine: true, seed: "sample_id\trun_id\tpath\tstatus") { sample, run, fq, status ->
                "${sample}\t${run}\t${fq}\t${status}"
            }

        manifestValid = checkResults
            .map { sample, run, fq, status ->
                // Use groupKey to signal groupTuple when a sample is complete
                def count = sampleCounts[sample]
                tuple(groupKey(sample, count), run, fq, status)
            }
            .groupTuple(by: 0) // Group by sample -> [sampleKey, [runs], [fqs], [statuses]]
            .flatMap { sampleKey, runs, fqs, statuses ->
                def sample = sampleKey.toString() // Unwrap key
                if (statuses.any { it != "OK" }) {
                    log.warn "Skipping sample ${sample} due to corrupt files."
                    return []
                }
                // Re-emit individual valid runs for this sample
                def validRuns = []
                for (int i=0; i<runs.size(); i++) {
                    validRuns << tuple(sample, runs[i], fqs[i])
                }
                return validRuns
            }
    }

    if (params.dumpFastqRuns) {
        def mv = manifestValid.branch { item ->
            main: true
            debug: true
        }
        mv.debug.collectFile(name: "debug_manifest_valid.tsv", storeDir: params.outdir, newLine: true, seed: "sample_id\trun_id\tfastq_path") { sample, run, fq ->
            "${sample}\t${run}\t${fq}"
        }
        manifestValid = mv.main

        Channel.fromList(manifestResolved).collectFile(name: "debug_manifest_resolved.tsv", storeDir: params.outdir, newLine: true, seed: "sample_id\trun_id\tfastq_path") { sample, run, fq ->
            "${sample}\t${run}\t${fq}"
        }
    }

    def makeFastqRuns = { rowsCh ->
        def grouped = rowsCh
            .map { sample, run, fq ->
                def fqName = file(fq).name
                def readNum = inferReadNumber(fqName)
                def runKey = "${sample}:${run}"
                // Use groupKey to signal groupTuple when a run is complete
                def count = runCounts[runKey] ?: 0
                // log.info "Mapping ${runKey} count=${count} file=${fqName}"
                tuple(groupKey(runKey, count), sample, run, readNum, fq)
            }
            .groupTuple(by: 0)
            .map { key, samples, runs, readNums, files ->
                def sample = samples[0]
                def run = runs[0]
                def read1s = []
                def read2s = []
                def singles = []
                readNums.eachWithIndex { num, idx ->
                    if (num == 1) read1s << files[idx]
                    else if (num == 2) read2s << files[idx]
                    else singles << files[idx]
                }
                if (singles && (read1s || read2s)) {
                    log.warn "Skipping ${sample} ${run}: mixed numbered and unnumbered FASTQs"
                    return tuple("skip", sample, run, "mixed_numbered_and_unnumbered", read1s.size(), read2s.size(), singles.size(), files.collect { it.getName() }.join(","))
                }
                if (read1s.size() == 1 && read2s.size() == 1 && singles.isEmpty()) {
                    return tuple("ok", sample, run, "paired", unwrapSingleValue(read1s[0]), unwrapSingleValue(read2s[0]))
                }
                if (read1s.isEmpty() && read2s.isEmpty() && singles.size() == 1) {
                    log.warn "Treating ${sample} ${run} as single-end: ${singles[0].getName()}"
                    return tuple("ok", sample, run, "single", unwrapSingleValue(singles[0]), null)
                }
                if (read1s.size() > 1 || read2s.size() > 1) {
                    log.warn "Skipping ${sample} ${run}: multiple R1/R2 files (R1=${read1s.size()} R2=${read2s.size()})"
                    return tuple("skip", sample, run, "multiple_r1_or_r2", read1s.size(), read2s.size(), singles.size(), files.collect { it.getName() }.join(","))
                }
                log.warn "Skipping ${sample} ${run}: could not form read pairs (R1=${read1s.size()} R2=${read2s.size()} singles=${singles.size()})"
                return tuple("skip", sample, run, "could_not_form_pairs", read1s.size(), read2s.size(), singles.size(), files.collect { it.getName() }.join(","))
            }

        def branched = grouped.branch { item ->
            ok: item[0] == "ok"
            skip: item[0] == "skip"
        }

        def okRuns = branched.ok.map { tag, sample, run, layout, read1, read2 ->
            tuple(sample, run, layout, read1, read2)
        }
        def skipped = branched.skip.map { tag, sample, run, reason, r1c, r2c, sc, files ->
            tuple(sample, run, reason, r1c, r2c, sc, files)
        }

        return tuple(okRuns, skipped)
    }

    def (fastqRuns, skippedFastqRuns) = makeFastqRuns(manifestValid)
    if (params.dumpFastqRuns) {
        skippedFastqRuns.collectFile(name: "debug_fastq_runs_skipped.tsv", storeDir: params.outdir, newLine: true,
            seed: "sample_id\trun_id\treason\tr1_count\tr2_count\tsingle_count\tfiles") { sample, run, reason, r1c, r2c, sc, files ->
            "${sample}\t${run}\t${reason}\t${r1c}\t${r2c}\t${sc}\t${files}"
        }
    }

    def fastqRuns_for_align = fastqRuns
    if (params.dumpFastqRuns) {
        def fr = fastqRuns.branch { item ->
            main: true
            debug: true
        }
        fr.debug.collectFile(name: "debug_fastq_runs_ok.tsv", storeDir: params.outdir, newLine: true,
                seed: "sample_id\trun_id\tlayout\tread1\tread2") { sample, run, layout, read1, read2 ->
                def r2 = read2 ? read2.toString() : ""
                "${sample}\t${run}\t${layout}\t${read1}\t${r2}"
            }
        fastqRuns_for_align = fr.main
    }

    def existing_bams = Channel.empty()
    def runs_missing = fastqRuns_for_align

    if (params.reuseAlignments) {
        def runs_with_status = fastqRuns_for_align
            .map { sample, run, layout, read1, read2 ->
                def out_bam = file("${params.outdir}/align/${sample}.${run}.bam")
                def out_bai = file("${params.outdir}/align/${sample}.${run}.bam.bai")
                def real_bam = resolveRealFileRef(out_bam)
                def real_bai = resolveRealFileRef(out_bai)
                def has_bam = (real_bam && real_bai)
                tuple(has_bam, sample, run, layout, read1, read2, real_bam, real_bai)
            }

        existing_bams = runs_with_status
            .filter { it[0] }
            .map { has_bam, sample, run, layout, read1, read2, real_bam, real_bai ->
                tuple(sample, run, real_bam, real_bai)
            }

        runs_missing = runs_with_status
            .filter { !it[0] }
            .map { has_bam, sample, run, layout, read1, read2, real_bam, real_bai ->
                tuple(sample, run, layout, read1, read2)
            }
    }

    def fastqRuns_paired = runs_missing
        .filter { it[2] == "paired" }
        .map { sample, run, layout, read1, read2 -> tuple(sample, run, read1, read2) }

    def fastqRuns_single = runs_missing
        .filter { it[2] == "single" }
        .map { sample, run, layout, read1, read2 -> tuple(sample, run, read1) }

    def ref_bundle = PREPARE_REF(params.ref_fasta).map { ref_dir -> unwrapSingleValue(ref_dir) }

    if (skipFastqc) {
        log.info "Skipping FASTQC steps"
    } else {
        FASTQC(fastqRuns_paired)
        FASTQC_SINGLE(fastqRuns_single)
    }
    ALIGN_BWA(fastqRuns_paired, ref_bundle)
    ALIGN_BWA_SINGLE(fastqRuns_single, ref_bundle)

    def align_out = ALIGN_BWA.out[0]
        .mix(ALIGN_BWA_SINGLE.out[0])
        .mix(existing_bams)
        // Filter out failures (where BAM is null/empty)
        .filter { it[2] != null }

    // Calculate expected number of runs per sample from the valid fastq runs
    def expected_run_counts = fastqRuns_for_align
        .map { it[0] } // Extract sample_id
        .collect()     // Collect all samples into a list
        .map { samples -> samples.countBy { it } } // Groovy countBy on the list

    def bams_checked = align_out
        .map { sample, run, bam, bai -> tuple(sample, bam) }
        .groupTuple(by: 0)
        .combine(expected_run_counts)
        .map { sample, bams, countMap ->
            def expected = countMap[sample] ?: 0
            def aligned = bams.size()
            if (aligned < expected) {
                log.warn "Skipping variant calling for ${sample}: ${aligned}/${expected} runs aligned successfully."
            }
            tuple(sample, bams, expected, aligned)
        }

    def missing_samples = bams_checked
        .filter { it[3] < it[2] }
        .map { sample, bams, expected, aligned -> tuple(sample, expected, aligned) }

    def missing_branch = missing_samples.branch { report: true; check: true }
    missing_branch.report.collectFile(name: "missing_alignments.tsv", storeDir: params.outdir, newLine: true,
        seed: "sample_id\texpected_runs\taligned_runs") { sample, expected, aligned ->
        "${sample}\t${expected}\t${aligned}"
    }

    def bams_by_sample = bams_checked
        .filter { it[3] >= it[2] }
        .map { sample, bams, expected, aligned -> tuple(sample, bams) }

    if (params.requireAllAlignments) {
        missing_branch.check.collect().map { rows ->
            if (rows && rows.size() > 0) {
                def details = rows.take(10).collect { r -> "${r[0]} ${r[2]}/${r[1]}" }.join("; ")
                error "Missing alignments for ${rows.size()} sample(s): ${details}"
            }
            return true
        }
    }

    MERGE_BAMS(bams_by_sample)
    CALL_VARIANTS(MERGE_BAMS.out, ref_bundle)
}

workflow.onComplete {
    def outDir = file(resolveOutdirPath(params.outdir))
    outDir.mkdirs()

    def failureDir = outDir.resolve("_failure_records")
    def reportFile = outDir.resolve("execution_failures.tsv")

    def lines = []
    if (failureDir.exists()) {
        failureDir
            .listFiles()
            ?.findAll { it.isFile() && it.name.endsWith(".tsv") }
            ?.sort { a, b -> a.name <=> b.name }
            ?.each { f ->
                f.eachLine { line ->
                    def trimmed = line?.toString()?.trim()
                    if (trimmed) lines << trimmed
                }
            }
    }

    reportFile.text = lines ? (lines.join("\n") + "\n") : ""
}

process PREPARE_REF {
    tag "hg38"

    input:
    val ref_fasta

    output:
    path "ref"

    script:
    """
    mkdir -p ref
    
    # Original file (absolute path from params.ref_fasta)
    ORIG_FA="${ref_fasta}"
    
    # Symlink the fasta to ref/genome.fa
    ln -s "\$ORIG_FA" ref/genome.fa
    
    # Check/Create BWA or BWA-MEM2 index in original location
    BWA_CMD="${params.bwa}"
    USE_MEM2=0
    if [[ "\$BWA_CMD" == *bwa-mem2* ]]; then
        USE_MEM2=1
    fi

    if [ "\$USE_MEM2" -eq 1 ]; then
        NEED_MEM2=0
        for ext in 0123 amb ann bwt.2bit.64 pac; do
            if [ ! -f "\$ORIG_FA.\$ext" ]; then
                NEED_MEM2=1
            fi
        done
        if [ "\$NEED_MEM2" -eq 1 ]; then
            echo "Indexing (bwa-mem2) \$ORIG_FA..."
            ${params.bwa} index "\$ORIG_FA"
        fi
    else
        NEED_BWA=0
        for ext in amb ann bwt pac sa; do
            if [ ! -f "\$ORIG_FA.\$ext" ]; then
                NEED_BWA=1
            fi
        done
        if [ "\$NEED_BWA" -eq 1 ]; then
            echo "Indexing (bwa) \$ORIG_FA..."
            ${params.bwa} index "\$ORIG_FA"
        fi
    fi
    
    # Check/Create FAI in original location
    if [ ! -f "\$ORIG_FA.fai" ]; then
        echo "Indexing (fai) \$ORIG_FA..."
        ${params.samtools} faidx "\$ORIG_FA"
    fi

    # Symlink indexes to ref/
    if [ "\$USE_MEM2" -eq 1 ]; then
        for ext in 0123 amb ann bwt.2bit.64 pac; do
            if [ -f "\$ORIG_FA.\$ext" ]; then
                ln -s "\$ORIG_FA.\$ext" ref/genome.fa.\$ext
            fi
        done
    else
        for ext in amb ann bwt pac sa; do
            if [ -f "\$ORIG_FA.\$ext" ]; then
                ln -s "\$ORIG_FA.\$ext" ref/genome.fa.\$ext
            fi
        done
    fi
    
    if [ -f "\$ORIG_FA.fai" ]; then
        ln -s "\$ORIG_FA.fai" ref/genome.fa.fai
    fi
    """
}

process CHECK_FASTQ {
    tag "${sample}:${run}"

    input:
    tuple val(sample), val(run), path(fq)

    output:
    tuple val(sample), val(run), val(fq), path("status.txt")

    script:
    def fqName = fq.getName()
    """
  status="OK"
  if [[ "${fqName}" == *.gz ]]; then
      gzip -t ${fq} || status="TRUNCATED_GZ"
  fi
  echo "\${status}" > status.txt
  """
}

process FASTQC {
    tag "${sample}:${run}"
    publishDir "${params.outdir}/fastqc", mode: 'copy'

    input:
    tuple val(sample), val(run), path(read1), path(read2)

    output:
    tuple val(sample), val(run), path("*_fastqc.html"), path("*_fastqc.zip"), optional: true
    path "fastqc_fail.tsv", optional: true

    script:
    def r1_name = read1.getName().replaceAll(/\.f(?:ast)?q(\.gz)?$/, "")
    def r2_name = read2.getName().replaceAll(/\.f(?:ast)?q(\.gz)?$/, "")
    def failDir = "${resolveOutdirPath(params.outdir)}/_failure_records"
    
    def r1_html = file("${params.outdir}/fastqc/${r1_name}_fastqc.html")
    def r1_zip = file("${params.outdir}/fastqc/${r1_name}_fastqc.zip")
    def r2_html = file("${params.outdir}/fastqc/${r2_name}_fastqc.html")
    def r2_zip = file("${params.outdir}/fastqc/${r2_name}_fastqc.zip")

    if (r1_html.exists() && r1_zip.exists() && r2_html.exists() && r2_zip.exists()) {
        """
        ln -s '${r1_html}' ${r1_name}_fastqc.html
        ln -s '${r1_zip}' ${r1_name}_fastqc.zip
        ln -s '${r2_html}' ${r2_name}_fastqc.html
        ln -s '${r2_zip}' ${r2_name}_fastqc.zip
        """
    } else {
        """
        set +e
        ${params.fastqc} -t ${task.cpus} ${read1} ${read2} > fastqc.out 2> fastqc.err
        rc=\$?
        if [ \$rc -ne 0 ]; then
            reason=\$(awk 'NF{line=\$0} END{print line}' fastqc.err | tr '\\t' ' ' | sed -E 's/[[:space:]]+/ /g; s/^ //; s/ \$//')
            if [ -z "\$reason" ]; then
                reason="exit_\${rc}"
            fi
            reason=\$(printf '%s' "\$reason" | cut -c1-300)
            printf "FASTQC\\t${sample}\\t${run}\\tFAILED\\t%s\\n" "\$reason" > fastqc_fail.tsv
            mkdir -p '${failDir}'
            printf "FASTQC\\t${sample}\\t${run}\\tFAILED\\t%s\\n" "\$reason" > '${failDir}/FASTQC.${sample}.${run}.tsv'
        fi
        exit 0
        """
    }
}

process FASTQC_SINGLE {
    tag "${sample}:${run}"
    publishDir "${params.outdir}/fastqc", mode: 'copy'

    input:
    tuple val(sample), val(run), path(read1)

    output:
    tuple val(sample), val(run), path("*_fastqc.html"), path("*_fastqc.zip"), optional: true
    path "fastqc_fail.tsv", optional: true

    script:
    def r1_name = read1.getName().replaceAll(/\.f(?:ast)?q(\.gz)?$/, "")
    def failDir = "${resolveOutdirPath(params.outdir)}/_failure_records"
    
    def r1_html = file("${params.outdir}/fastqc/${r1_name}_fastqc.html")
    def r1_zip = file("${params.outdir}/fastqc/${r1_name}_fastqc.zip")

    if (r1_html.exists() && r1_zip.exists()) {
        """
        ln -s '${r1_html}' ${r1_name}_fastqc.html
        ln -s '${r1_zip}' ${r1_name}_fastqc.zip
        """
    } else {
        """
        set +e
        ${params.fastqc} -t ${task.cpus} ${read1} > fastqc.out 2> fastqc.err
        rc=\$?
        if [ \$rc -ne 0 ]; then
            reason=\$(awk 'NF{line=\$0} END{print line}' fastqc.err | tr '\\t' ' ' | sed -E 's/[[:space:]]+/ /g; s/^ //; s/ \$//')
            if [ -z "\$reason" ]; then
                reason="exit_\${rc}"
            fi
            reason=\$(printf '%s' "\$reason" | cut -c1-300)
            printf "FASTQC\\t${sample}\\t${run}\\tFAILED\\t%s\\n" "\$reason" > fastqc_fail.tsv
            mkdir -p '${failDir}'
            printf "FASTQC\\t${sample}\\t${run}\\tFAILED\\t%s\\n" "\$reason" > '${failDir}/FASTQC.${sample}.${run}.tsv'
        fi
        exit 0
        """
    }
}

process ALIGN_BWA {
    tag "${sample}:${run}"
    publishDir "${params.outdir}/align", mode: 'symlink'
    errorStrategy 'ignore'

    input:
    tuple val(sample), val(run), path(read1), path(read2)
    path ref_dir

    output:
    tuple val(sample), val(run), path("${sample}.${run}.bam"), path("${sample}.${run}.bam.bai"), optional: true
    path "align_fail.tsv", optional: true

    script:
    def out_bam = file("${params.outdir}/align/${sample}.${run}.bam")
    def out_bai = file("${params.outdir}/align/${sample}.${run}.bam.bai")
    def failDir = "${resolveOutdirPath(params.outdir)}/_failure_records"
    def resolveRealFile = { f ->
        try {
            def p = (f instanceof java.nio.file.Path) ? f : f.toPath()
            if (!java.nio.file.Files.exists(p)) return null
            def real = p.toRealPath()
            if (!java.nio.file.Files.isRegularFile(real)) return null
            if (java.nio.file.Files.size(real) <= 0) return null
            return real.toFile()
        } catch (Exception e) {
            return null
        }
    }
    def real_bam = resolveRealFile(out_bam)
    def real_bai = resolveRealFile(out_bai)
    
    if (real_bam && real_bai) {
        """
        ln -s '${real_bam}' ${sample}.${run}.bam
        ln -s '${real_bai}' ${sample}.${run}.bam.bai
        """
    } else {
        """
        set +e
        set -o pipefail
        (${params.bwa} mem -t ${task.cpus} -R '@RG\\tID:${run}\\tSM:${sample}\\tPL:ILLUMINA' \
            ${ref_dir}/genome.fa ${read1} ${read2} | \
            ${params.samtools} sort -@ ${task.cpus} -o ${sample}.${run}.bam) 2> >(tee align.err >&2)
        rc=\$?
        if [ \$rc -eq 0 ]; then
            ${params.samtools} index -@ ${task.cpus} ${sample}.${run}.bam 2>> align.err
            rc=\$?
        fi
        if [ \$rc -ne 0 ]; then
            reason=\$(awk 'NF{line=\$0} END{print line}' align.err | tr '\\t' ' ' | sed -E 's/[[:space:]]+/ /g; s/^ //; s/ \$//')
            if [ -z "\$reason" ]; then
                reason="exit_\${rc}"
            fi
            reason=\$(printf '%s' "\$reason" | cut -c1-300)
            printf "ALIGN\\t${sample}\\t${run}\\tFAILED\\t%s\\n" "\$reason" > align_fail.tsv
            mkdir -p '${failDir}'
            printf "ALIGN\\t${sample}\\t${run}\\tFAILED\\t%s\\n" "\$reason" > '${failDir}/ALIGN.${sample}.${run}.tsv'
            rm -f ${sample}.${run}.bam ${sample}.${run}.bam.bai
            exit \$rc
        fi
        """
    }
}

process ALIGN_BWA_SINGLE {
    tag "${sample}:${run}"
    publishDir "${params.outdir}/align", mode: 'symlink'
    errorStrategy 'ignore'

    input:
    tuple val(sample), val(run), path(read1)
    path ref_dir

    output:
    tuple val(sample), val(run), path("${sample}.${run}.bam"), path("${sample}.${run}.bam.bai"), optional: true
    path "align_fail.tsv", optional: true

    script:
    def out_bam = file("${params.outdir}/align/${sample}.${run}.bam")
    def out_bai = file("${params.outdir}/align/${sample}.${run}.bam.bai")
    def failDir = "${resolveOutdirPath(params.outdir)}/_failure_records"
    def resolveRealFile = { f ->
        try {
            def p = (f instanceof java.nio.file.Path) ? f : f.toPath()
            if (!java.nio.file.Files.exists(p)) return null
            def real = p.toRealPath()
            if (!java.nio.file.Files.isRegularFile(real)) return null
            if (java.nio.file.Files.size(real) <= 0) return null
            return real.toFile()
        } catch (Exception e) {
            return null
        }
    }
    def real_bam = resolveRealFile(out_bam)
    def real_bai = resolveRealFile(out_bai)
    
    if (real_bam && real_bai) {
        """
        ln -s '${real_bam}' ${sample}.${run}.bam
        ln -s '${real_bai}' ${sample}.${run}.bam.bai
        """
    } else {
        """
        set +e
        set -o pipefail
        (${params.bwa} mem -t ${task.cpus} -R '@RG\\tID:${run}\\tSM:${sample}\\tPL:ILLUMINA' \
            ${ref_dir}/genome.fa ${read1} | \
            ${params.samtools} sort -@ ${task.cpus} -o ${sample}.${run}.bam) 2> >(tee align.err >&2)
        rc=\$?
        if [ \$rc -eq 0 ]; then
            ${params.samtools} index -@ ${task.cpus} ${sample}.${run}.bam 2>> align.err
            rc=\$?
        fi
        if [ \$rc -ne 0 ]; then
            reason=\$(awk 'NF{line=\$0} END{print line}' align.err | tr '\\t' ' ' | sed -E 's/[[:space:]]+/ /g; s/^ //; s/ \$//')
            if [ -z "\$reason" ]; then
                reason="exit_\${rc}"
            fi
            reason=\$(printf '%s' "\$reason" | cut -c1-300)
            printf "ALIGN\\t${sample}\\t${run}\\tFAILED\\t%s\\n" "\$reason" > align_fail.tsv
            mkdir -p '${failDir}'
            printf "ALIGN\\t${sample}\\t${run}\\tFAILED\\t%s\\n" "\$reason" > '${failDir}/ALIGN.${sample}.${run}.tsv'
            rm -f ${sample}.${run}.bam ${sample}.${run}.bam.bai
            exit \$rc
        fi
        """
    }
}

process MERGE_BAMS {
    tag "${sample}"
    publishDir "${params.outdir}/merged", mode: 'symlink'

    input:
    tuple val(sample), path(bams)

    output:
    tuple val(sample), path("${sample}.bam"), path("${sample}.bam.bai")

    script:
    """
    ${params.samtools} merge -@ ${task.cpus} -f ${sample}.bam ${bams}
    ${params.samtools} index -@ ${task.cpus} ${sample}.bam
    """
}

process CALL_VARIANTS {
    tag "${sample}"
    publishDir "${params.outdir}/vcfs", mode: 'copy'

    input:
    tuple val(sample), path(bam), path(bai)
    path ref_dir

    output:
    tuple val(sample), path("${sample}.vcf.gz"), path("${sample}.vcf.gz.tbi")

    script:
    """
    ${params.bcftools} mpileup -f ${ref_dir}/genome.fa -Ou ${bam} | \
        ${params.bcftools} call -mv -Oz -o ${sample}.vcf.gz

    ${params.bcftools} index -t ${sample}.vcf.gz
    """
}
