// Modified in the ziczhang/MPRAflow maintenance fork.

def option(key, fallback) {
    return params.containsKey(key) ? params[key] : fallback
}

def inputFile(key) {
    if (!params.containsKey(key)) error "Missing required option --${key}"
    return file(params[key], checkIfExists: true, glob: false)
}

process PREPARE_ASSOCIATION {
    label 'shorttime'
    publishDir "${params.outdir}/${params.name}", mode: 'copy', saveAs: { f -> f in ['design_rmIllegalChars.fa', 'label_rmIllegalChars.txt', 'count_fastq.txt'] ? f : null }

    input:
    path fw, stageAs: 'fw/input'
    path bc, stageAs: 'bc/input'
    path ref, stageAs: 'ref/input'
    path rv, stageAs: 'rv/*'
    path labels, stageAs: 'labels/*'
    val batchSize
    path helper

    output:
    path 'parts/p*', emit: chunks
    path 'design_rmIllegalChars.fa', emit: design
    path 'label_rmIllegalChars.txt', emit: labels
    path 'count_fastq.txt', emit: lines

    script:
    def reverseOption = rv ? '--reverse rv/*' : ''
    def labelOption = labels ? '--labels labels/*' : ''
    """
    python "${helper}" --forward "${fw}" --barcode "${bc}" --design "${ref}" ${reverseOption} ${labelOption} --split ${batchSize}
    """
}

process INDEX_ASSOCIATION_DESIGN {
    label 'shorttime'
    input:
    path design
    output:
    path 'ref.*'
    script:
    """
    bwa index -p ref "${design}"
    """
}

process MATCH_ASSOCIATION_CHUNK {
    tag "${chunk.name}"
    label 'longtime'
    input:
    path chunk
    path design
    path indexFiles
    val aligner
    val exactStrand
    val maxEdits
    val minOverlap
    val mismatchPct
    val mapq
    val cigar
    val baseq
    val bcLength
    path helper

    output:
    path '*.support.pickle', emit: support
    path '*.audit.*', emit: evidence

    script:
    def match = """python "${helper}" chunk --reads reads.fq --design "${design}" --aligner ${aligner} \
        --mapq ${mapq} --cigar '${cigar}' --baseq ${baseq} --bc-length ${bcLength} \
        --output "${chunk.name}.support.pickle" --read-ids "${chunk}/read_ids.tsv.gz" """
    def collectEvidence
    if (aligner == 'mem') {
        collectEvidence = "bwa mem ref reads.fq | ${match} --bam - --evidence - | samtools sort -T sort-tmp -o ${chunk.name}.audit.bam -"
    } else {
        def editOption = aligner == 'global' ? "--max-edits ${maxEdits}" : ''
        collectEvidence = "${match} --exact-strand ${exactStrand} ${editOption} --evidence ${chunk.name}.audit.tsv.gz"
    }
    """
    set -o pipefail
    if [[ -f "${chunk}/reverse.fq" ]]; then
        fastq-join -m ${minOverlap} -p ${mismatchPct} "${chunk}/forward.fq" "${chunk}/reverse.fq" -o /dev/null -o /dev/null -o reads.fq
    else
        ln -s "${chunk}/forward.fq" reads.fq
    fi
    ${collectEvidence}
    rm -f reads.fq
    """
}

process PUBLISH_ASSOCIATION_EVIDENCE {
    label 'longtime'
    publishDir "${params.outdir}/${params.name}", mode: 'copy', failOnError: true
    input:
    path chunks
    val prefix
    val aligner

    output:
    path(aligner != 'mem' ? "${prefix}_association_reads.tsv.gz" : "${prefix}_association.bam")
    path "${prefix}_association.bam.bai", optional: true

    script:
    def distanceColumn = aligner == 'global' ? '\tedit_distance' : ''
    if (aligner != 'mem')
        """
        set -o pipefail
        export LC_ALL=C
        printf 'read_id\tbarcode\tmin_barcode_phred\tmatch_status\tcre\tread_filter${distanceColumn}\n' | gzip -nc > ${prefix}_association_reads.tsv.gz
        printf '%s\\0' p*.audit.tsv.gz | xargs -0 cat -- >> ${prefix}_association_reads.tsv.gz
        """
    else
        """
        export LC_ALL=C
        parts=(p*.audit.bam)
        if [[ \${#parts[@]} == 1 ]]; then
            ln -L "\${parts[0]}" ${prefix}_association.bam || cp "\${parts[0]}" ${prefix}_association.bam
        else
            printf '%s\n' "\${parts[@]}" > chunks.list
            samtools merge -c -p -b chunks.list -o ${prefix}_association.bam
        fi
        samtools quickcheck ${prefix}_association.bam
        samtools index ${prefix}_association.bam
        """
}

process ASSIGN_ASSOCIATION_BARCODES {
    label 'longtime'
    publishDir "${params.outdir}/${params.name}", mode: 'copy'
    input:
    path chunks
    path lines
    path labels
    val prefix
    val aligner
    val exactStrand
    val maxEdits
    val minCov
    val minFrac
    path helper
    path filterHelper

    output:
    path "${prefix}_*.pickle"
    path "${prefix}_*.feather"
    path "${prefix}_*.png"
    path "${prefix}_association_qc.tsv"
    path '*_count_summary.txt'
    path 'count_merged.txt'

    script:
    def editOption = aligner == 'global' ? "--max-edits ${maxEdits}" : ''
    def strandOption = aligner != 'mem' ? "--exact-strand ${exactStrand}" : ''
    """
    python "${helper}" combine --aligner ${aligner} ${strandOption} ${editOption} --chunks *.support.pickle --raw-lines "${lines}" --prefix "${prefix}"
    python "${filterHelper}" "${prefix}" "${prefix}_coords_to_barcodes.pickle" \
        "${prefix}_barcodes_per_candidate-no_repeats-no_jackpots.feather" ${minCov} ${minFrac} "${labels}"
    """
}

workflow {
    if (option('help', false) || option('h', false)) {
        log.info '''MPRAflow association
  nextflow run association.nf --name LIBRARY --design DESIGN.fa --fastq-insert INSERT.fq.gz --fastq-bc BARCODE.fq.gz
  --fastq-insertPE FILE        reverse insert FASTQ for paired-end merging
  --min-overlap N             minimum paired-end overlap in bases (15)
  --max-mismatch-pct N        maximum paired-end overlap difference in percent (8)
  --aligner exact|global|mem full-length exact (default), Edlib global, or BWA-MEM on both strands
  --max-edits N               required for global: maximum substitutions + inserted/deleted bases
  --exact-strand MODE         insert orientation relative to design FASTA: forward (default), reverse, both
  --mapq N --cigar CIGAR      BWA primary alignment filters (30 and no CIGAR filter)
  --baseq Q --bc-length N     minimum barcode Phred score (30), exact barcode length (default unrestricted)
  --min-cov N --min-frac F    minimum per-CRE barcode support (3) and fraction (0.5)
  --labels FILE               optional two-column TSV, CRE identifier and label
  --split N --outdir DIR      records per chunk (2000000) and output directory (outs)

  Exact and global matching save <name>_association_reads.tsv.gz. BWA-MEM saves <name>_association.bam
  and its index. These files and the assignment dictionary are in <outdir>/<name>/.'''
    } else {
        def prefix = option('name', '').toString()
        if (!(prefix ==~ /[A-Za-z0-9_][A-Za-z0-9_.-]*/)) error 'Supply a file-safe association --name'
        def aligner = option('aligner', 'exact')
        if (!(aligner in ['exact','global','mem'])) error '--aligner must be exact, global or mem'
        def maxEdits = option('maxEdits', '').toString()
        if (aligner == 'global' && (!(maxEdits ==~ /[0-9]+/) || !maxEdits.isInteger())) error '--aligner global requires a nonnegative integer --max-edits'
        if (aligner != 'global' && params.containsKey('maxEdits')) error '--max-edits requires --aligner global'
        def exactStrand = option('exactStrand', 'forward')
        if (!(exactStrand in ['forward','reverse','both'])) error '--exact-strand must be forward, reverse or both'
        if (aligner == 'mem' && params.containsKey('exactStrand')) error '--exact-strand requires --aligner exact or global'
        def minCov = option('minCov', 3).toString().toInteger()
        def minFrac = option('minFrac', 0.5).toString().toBigDecimal()
        def batchSize = option('split', 2000000).toString().toInteger()
        def minOverlap = option('minOverlap', 15).toString().toInteger()
        def mismatchPct = option('maxMismatchPct', 8).toString().toInteger()
        def bcLength = option('bcLength', 0).toString().toInteger()
        def baseq = option('baseq', 30).toString().toInteger()
        def mapq = option('mapq', 30).toString().toInteger()
        def cigar = option('cigar', 'n').toString()
        if (minCov < 0 || minFrac < 0 || minFrac > 1) error 'Require --min-cov >= 0 and --min-frac between 0 and 1'
        if (batchSize < 1 || minOverlap < 1 || mismatchPct < 0 || mismatchPct > 100) error 'Invalid FASTQ chunk size, minimum overlap or mismatch percentage'
        if (bcLength < 0 || baseq < 0 || baseq > 93) error 'Invalid barcode length or minimum Phred score'
        if (!(cigar ==~ /n|(?:[1-9][0-9]*[MIDNSHP=X])+/)) error 'Invalid --cigar value'
        if (aligner != 'mem' && (params.containsKey('mapq') || params.containsKey('cigar'))) {
            log.warn '--mapq and --cigar apply only to BWA-MEM.'
        }
        def reverse = params.containsKey('fastqInsertPE') ? inputFile('fastqInsertPE') : []
        def labels = params.containsKey('labels') ? inputFile('labels') : []
        PREPARE_ASSOCIATION(inputFile('fastqInsert'), inputFile('fastqBc'), inputFile('design'), reverse, labels,
            batchSize, file("${projectDir}/src/prepare_association.py"))
        def indexes = aligner == 'mem' ? INDEX_ASSOCIATION_DESIGN(PREPARE_ASSOCIATION.out.design) : []
        def helper = file("${projectDir}/src/association_matches.py")
        MATCH_ASSOCIATION_CHUNK(PREPARE_ASSOCIATION.out.chunks.flatten(), PREPARE_ASSOCIATION.out.design, indexes,
            aligner, exactStrand, maxEdits, minOverlap, mismatchPct, mapq, cigar, baseq, bcLength, helper)
        PUBLISH_ASSOCIATION_EVIDENCE(MATCH_ASSOCIATION_CHUNK.out.evidence.collect(), prefix, aligner)
        ASSIGN_ASSOCIATION_BARCODES(MATCH_ASSOCIATION_CHUNK.out.support.collect(), PREPARE_ASSOCIATION.out.lines,
            PREPARE_ASSOCIATION.out.labels, prefix, aligner, exactStrand, maxEdits, minCov, minFrac, helper, file("${projectDir}/src/nf_filter_barcodes.py"))
    }
}
