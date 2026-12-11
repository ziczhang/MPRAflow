#!/usr/bin/env nextflow
// Modified in the ziczhang/MPRAflow maintenance fork.
// Saturation Mutagenesis Association Utility, originally by Max Schubach and Martin Kircher.
// https://github.com/shendurelab/MPRAflow

params.split = 2000000

def helpMessage() {
    log.info """
    MPRAflow saturation mutagenesis association
    nextflow run association_saturationMutagenesis.nf --fastq-insert R1.fastq.gz --fastq-insertPE R2.fastq.gz --fastq-bc BC.fastq.gz --design reference.fa --name library

    --bc-length          Barcode length (default 15)
    --clipping-penalty   BWA MEM clipping penalty (default 80)
    --min-ireads         Minimum gapped reads for indel candidates (default 3)
    --split              Reads per FASTQ chunk (default 2000000)
    --outdir             Output directory (default outs)
    --h, --help          Print this help message
    """.stripIndent()
}

// Step 1: Give each chunk its position before joining the three independent streams.
def indexedChunks(inputPath, chunkSize) {
    def number = 0
    return channel.fromPath(inputPath, checkIfExists: true)
        .splitFastq(by: chunkSize, file: true)
        .map { chunk ->
            number += 1
            tuple(number, chunk)
        }
}

process clean_design {
    tag 'design'
    label 'shorttime'
    publishDir "${params.outdir}/${params.name}", mode: 'copy'

    input:
    path design

    output:
    path 'design_rmIllegalChars.fa'

    script:
    """
    tr '[]' '__' < "$design" > design_rmIllegalChars.fa
    """
}

process create_BWA_ref {
    label 'shorttime'

    input:
    path design

    output:
    path "${design}.fai", emit: fai
    path "${design}.{amb,ann,bwt,pac,sa,dict}", emit: indexes

    script:
    """
    bwa index -a bwtsw "$design"
    samtools faidx "$design"
    samtools dict "$design" -o "${design}.dict"
    """
}

process get_name {
    label 'shorttime'

    input:
    path fai

    output:
    stdout

    script:
    """
    awk -F '\\t' 'NR == 1 {print \$1} END {if (NR != 1) {print "Expected one reference sequence" > "/dev/stderr"; exit 1}}' "$fai"
    """
}

process create_BAM {
    label 'longtime'

    input:
    tuple val(chunk), path(fw, stageAs: 'forward.fq'), path(rev, stageAs: 'reverse.fq'), path(bc, stageAs: 'barcode.fq')
    val element
    val bcLength
    path bamScripts

    output:
    tuple val(chunk), path("${element}.${chunk}.bam")

    script:
    """
    set -o pipefail
    fwd_length=\$(awk 'NR == 2 {print length; exit}' "$fw")
    rev_start=\$((fwd_length + $bcLength + 1))

    paste "$fw" "$bc" "$rev" | awk -F '\\t' -v fwd="\$fwd_length" -v bc="$bcLength" '
        function id(s) { sub(/[[:space:]].*/, "", s); sub(/\\/[123]\$/, "", s); return s }
        NF != 3 || \$1 == "" || \$2 == "" || \$3 == "" {print "Incomplete FASTQ triplet" > "/dev/stderr"; exit 1}
        NR % 4 == 1 {
            if (id(\$1) != id(\$2) || id(\$1) != id(\$3)) {print "FASTQ identifiers differ at " \$1 > "/dev/stderr"; exit 1}
            split(\$1, words, /[[:space:]]/); print words[1]; next
        }
        NR % 4 == 2 || NR % 4 == 0 {
            if (length(\$1) != fwd || length(\$2) < bc) {print "Unexpected FASTQ read length" > "/dev/stderr"; exit 1}
            print \$1 substr(\$2, 1, bc) \$3; next
        }
        {print "+"}
    ' | python -m FastQ2doubleIndexBAM -p -s "\$rev_start" -l "$bcLength" -m 0 --RG "$element" |
        python -m MergeTrimReadsBAM --FirstReadChimeraFilter '' --adapterFirstRead '' --adapterSecondRead '' -p --mergeoverlap > "${element}.${chunk}.bam"
    """
}

process collect_chunks {
    label 'shorttime'

    input:
    path bams
    val element

    output:
    path "${element}.bam"

    script:
    def inputs = bams.collect { p -> "'${p}'" }.join(' ')
    """
    samtools merge -c -p "${element}.bam" $inputs
    """
}

process PE_mapping {
    tag 'align'
    label 'longtime'

    input:
    path bam
    path design
    path indexes
    val element
    val clipping

    output:
    tuple path("aligned_${element}.bam"), path("aligned_${element}.bam.bai"), emit: alignment
    path "aligned_${element}.bam_stats", emit: stats

    script:
    """
    set -o pipefail
    # BWA -C transfers the original barcode and read-group tags from the FASTQ comments.
    to_fastq() {
        samtools view "\$@" "$bam" | awk 'BEGIN {OFS="\\n"} {
            tags = \$12; for (i = 13; i <= NF; i++) tags = tags "\\t" \$i
            print "@" \$1 " " tags, \$10, "+", \$11
        }'
    }
    {
        samtools view -H "$bam" | awk '\$1 == "@RG"'
        bwa mem -L "$clipping" -M -C "$design" <(to_fastq -F 513)
        bwa mem -L "$clipping" -M -C "$design" <(to_fastq -f 64) <(to_fastq -f 128) | awk '!/^@/'
    } | samtools sort -o "aligned_${element}.bam" -
    samtools index "aligned_${element}.bam"
    samtools flagstat "aligned_${element}.bam" > "aligned_${element}.bam_stats"
    """
}

process get_count {
    publishDir "${params.outdir}/${params.name}", mode: 'copy'
    label 'shorttime'

    input:
    tuple path(bam), path(bai)
    path design
    path fai
    val element
    val bcLength
    path extractBarcodes
    path filterBarcodes

    output:
    path "counts_${element}.filtered.tsv.gz", emit: filtered
    path "counts_${element}.tsv.gz", emit: counts

    script:
    """
    set -o pipefail
    python "$extractBarcodes" --BAMfield -f "$bcLength" "$bam" |
        sort -k1,1 -k2,2 | uniq -c | awk 'BEGIN{OFS="\\t"}{print \$2,\$3,\$1}' | gzip -c > "counts_${element}.tsv.gz"
    zcat "counts_${element}.tsv.gz" |
        python "$filterBarcodes" -f "$design" -r "${element}:20:-20" |
        gzip -c > "counts_${element}.filtered.tsv.gz"
    """
}

process extract_reads {
    label 'highmem'

    input:
    path counts
    tuple path(bam), path(bai)
    val bcLength
    path extractReads

    output:
    path 'reads/*/*.bam', optional: true

    script:
    """
    python "$extractReads" --BAMfield -f "$bcLength" -a "$counts" -m 10000 -o reads "$bam"
    """
}

process call_variants {
    label 'shorttime'

    input:
    tuple val(prefix), path(readBams)
    path fai
    path design
    val element
    val minReads
    path extractVariants

    output:
    path "variants_${prefix}.txt.gz"

    script:
    def inputs = readBams.collect { p -> "'${p}'" }.join(' ')
    """
    set -o pipefail
    region=\$(awk -F '\\t' -v id="$element" '\$1 == id {print \$1 ":20-" (\$2-20)}' "$fai")
    for bam in $inputs; do
        bc=\$(basename "\$bam" .bam)
        calls=\$(bcftools mpileup -A -m "$minReads" --fasta-ref "$design" "\$bam" | bcftools call -c -f GQ |
            python "$extractVariants" -r "\$region")
        echo "\$bc" \$calls
    done | gzip -c > "variants_${prefix}.txt.gz"
    """
}

process combine_variants {
    publishDir "${params.outdir}/${params.name}", mode: 'copy'
    label 'shorttime'

    input:
    path variants
    val element

    output:
    path "${element}.variants.txt.gz"

    script:
    def inputs = variants.collect { p -> "'${p}'" }.join(' ')
    """
    set -o pipefail
    if [[ -n "$inputs" ]]; then zcat $inputs | sort; fi | gzip -c > "${element}.variants.txt.gz"
    """
}

workflow {
    if (params.containsKey('h') || params.containsKey('help')) {
        helpMessage()
        exit(0)
    }
    [name: 'name', design: 'design', fastqInsert: 'fastq-insert', fastqInsertPE: 'fastq-insertPE', fastqBc: 'fastq-bc'].each { key, option ->
        if (!params.containsKey(key) || !params[key]) error("Missing --${option}")
    }
    def bcLength = (params.get('bcLength', 15) as Integer)
    def clipping = params.get('clippingPenalty', 80)
    def minReads = params.get('minIreads', 3)
    def chunkSize = params.split as Integer
    if (bcLength < 1 || chunkSize < 1) error('Barcode length and split size must be positive')

    design = clean_design(file(params.design, checkIfExists: true))
    reference = create_BWA_ref(design)
    element = get_name(reference.fai).map { name -> name.trim() }
    forward = indexedChunks(params.fastqInsert, chunkSize)
    reverse = indexedChunks(params.fastqInsertPE, chunkSize)
    barcodes = indexedChunks(params.fastqBc, chunkSize)
    chunks = forward.join(reverse, failOnMismatch: true).join(barcodes, failOnMismatch: true)
    def src = projectDir.resolve('src')
    def satMut = src.resolve('satMut')
    def bamScripts = ['FastQ2doubleIndexBAM.py', 'library.py', 'MergeTrimReadsBAM.py', 'MergeTrimReads.py'].collect { name -> src.resolve(name) }
    pieces = create_BAM(chunks, element, bcLength, bamScripts)
    sortedBams = pieces.toSortedList { a, b -> a[0] <=> b[0] }.map { pairs -> pairs.collect { pair -> pair[1] } }
    merged = collect_chunks(sortedBams, element)
    aligned = PE_mapping(merged, design, reference.indexes, element, clipping)
    counts = get_count(aligned.alignment, design, reference.fai, element, bcLength,
                       satMut.resolve('extractBarcodesBAM.py'), satMut.resolve('filterAssignmentBarcodes.py'))
    reads = extract_reads(counts.filtered, aligned.alignment, bcLength, satMut.resolve('extractReadsAssignmentSimple.py'))
    groups = reads.flatten().map { bam -> tuple(bam.baseName.take(5), bam) }.groupTuple()
    variants = call_variants(groups, reference.fai, design, element, minReads, satMut.resolve('extractVariants.py'))
    combine_variants(variants.toSortedList { a, b -> a.name <=> b.name }, element)
}
