#!/usr/bin/env nextflow
// Standard MPRAflow count workflow. Original pipeline by the MPRAflow authors.

def helpMessage() {
    log.info '''
    MPRAflow count
    nextflow run count.nf --dir FASTQ_DIRECTORY --e EXPERIMENT.csv [options]

      --e, --experiment-file   Experiment CSV (Condition, Replicate, DNA/RNA mates and UMIs)
      --design --association   Insert FASTA and association pickle for CRE activity
      --labels                 Optional insert group TSV
      --outdir                 Output directory (default outs)
      --bc-length              Designed barcode length for fixed-position consensus (default 15)
      --umi-length             UMI prefix length (default 10)
      --no-umi                 Count reads instead of distinct barcode/UMI pairs
      --merge_intersect        Require DNA and RNA in each replicate for CRE or MPRAnalyze tables (default false)
      --min-dna-counts         Minimum DNA count per barcode (default 0)
      --min-rna-counts         Minimum RNA count per barcode (default 0)
      --mpranalyze             Generate MPRAnalyze input tables
      --thresh                 Observed barcodes per insert in replicate summaries (default 10)
      --h, --help              Show this message
    '''.stripIndent()
}

// Quote generated shell arguments, including filenames and replicate labels.
def arg(value) {
    return "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

// Declared helper files participate in the Nextflow task cache and are available on workers.
def helpers(names) {
    return names.collect { name -> projectDir.resolve('src').resolve(name) }
}

process raw_counts {
    tag "${cond}/${rep}/${type}"
    label 'longtime'
    publishDir path: { "${params.outdir}/${cond}/${rep}" }, mode: 'copy'

    input:
    tuple val(cond), val(rep), val(type), path(fwd, stageAs: 'fwd/*'), path(rev, stageAs: 'rev/*'), path(umi, stageAs: 'umi/*')
    val(bcLength)
    val(umiLength)
    path(code, stageAs: 'count-src/*')

    output:
    tuple val(cond), val(rep), val(type), path("*_counts.tsv"), emit: counts
    path("*_raw_counts.tsv.gz")
    path("*_filtered_counts.tsv.gz")
    path("*_freqUMIs.txt"), optional: true
    path("*_consensus_qc.tsv")

    script:
    def prefix = arg("${cond}_${rep}_${type}")
    def umiOption = umi ? "--umi ${arg(umi)}" : ''
    def group = umi ? '''uniq -c | awk -v 'OFS=\t' '{print $2,$3,$1}' ''' : 'cat'
    def freq = umi ? '''
      {
        basename "${id}_filtered_counts.tsv.gz"
        gzip -cd "${id}_filtered_counts.tsv.gz" | cut -f 2 | sort | uniq -c | sort -nr | sed -n '1,10p'
        echo
      } > "${id}_freqUMIs.txt"
    ''' : ''
    """
    set -o pipefail
    export LC_ALL=C
    id=${prefix}
    python count-src/count_barcode_reads.py --forward ${arg(fwd)} --reverse ${arg(rev)} ${umiOption} \
      --bc-length ${bcLength} --umi-length ${umiLength} --qc "\${id}_consensus_qc.tsv" | \
      sort | ${group} | gzip -c > "\${id}_raw_counts.tsv.gz"
    gzip -cd "\${id}_raw_counts.tsv.gz" | \
      awk -v bc=${bcLength} -v umi=${umiLength} 'length(\$1) == bc && (NF == 1 || length(\$2) == umi) && !/N/' | \
      gzip -c > "\${id}_filtered_counts.tsv.gz"
    gzip -cd "\${id}_filtered_counts.tsv.gz" | cut -f 1 | uniq -c > "\${id}_counts.tsv"
    ${freq}
    awk '{n+=\$1} END {printf "counted_molecules\\t%.0f\\n", n+0}' "\${id}_counts.tsv" >> "\${id}_consensus_qc.tsv"
    """
}

process dna_rna_merge_counts {
    tag "${cond}/${rep}"
    label 'shorttime'
    publishDir path: { "${params.outdir}/${cond}/${rep}" }, mode: 'copy'
    input:
    tuple val(cond), val(rep), path(dna), path(rna)
    val(minDna)
    val(minRna)
    output:
    path("*_counts.tsv.gz")
    script:
    """
    set -o pipefail
    export LC_ALL=C
    awk -v min=${minDna} 'BEGIN {OFS="\\t"} \$1 >= min {print \$2,\$1}' ${arg(dna)} | sort -k1,1 > dna.sorted
    awk -v min=${minRna} 'BEGIN {OFS="\\t"} \$1 >= min {print \$2,\$1}' ${arg(rna)} | sort -k1,1 > rna.sorted
    join -t \$'\\t' dna.sorted rna.sorted | gzip -c > ${arg("${cond}_${rep}_counts.tsv.gz")}
    """
}

process dna_rna_merge {
    tag "${cond}/${rep}"
    label 'longtime'
    publishDir path: { "${params.outdir}/${cond}/${rep}" }, mode: 'copy'
    input:
    tuple val(cond), val(rep), path(dna), path(rna)
    path(design)
    path(association)
    val(intersect)
    val(bcLength)
    val(minDna)
    val(minRna)
    path(code, stageAs: 'count-src/*')
    output:
    tuple val(cond), val(rep), path("${cond}_${rep}_counts.tsv")
    script:
    """
    python count-src/merge_label.py --control-type DNA --control ${arg(dna)} --experiment ${arg(rna)} \
      --coord ${arg(association)} --design ${arg(design)} --merge-intersect ${arg(intersect)} --bc-length ${bcLength} \
      --min-dna-counts ${minDna} --min-rna-counts ${minRna} --output ${arg("${cond}_${rep}_counts.tsv")}
    """
}

process summarize_replicates {
    tag "${cond}"
    label 'shorttime'
    publishDir path: { "${params.outdir}/${cond}" }, mode: 'copy'
    input:
    tuple val(cond), val(replicates), path(tables)
    path(labels)
    val(thresh)
    path(code, stageAs: 'count-src/*')
    output:
    path("*.png")
    path("*_correlation.txt"), optional: true
    path("allreps.tsv")
    path("average_allreps.tsv")
    path("average_per_cre.tsv")
    script:
    def inputs = replicates.indices.collect { i -> "--counts ${arg(replicates[i])} ${arg(tables[i])}" }.join(' ')
    def groups = labels ? "--labels ${arg(labels)}" : ''
    """
    python count-src/summarize_replicates.py --condition ${arg(cond)} --thresh ${thresh} ${groups} ${inputs}
    """
}

process dna_rna_mpranalyze_merge {
    tag "${cond}/${rep}"
    label 'shorttime'
    publishDir path: { "${params.outdir}/${cond}/${rep}" }, mode: 'copy'
    input:
    tuple val(cond), val(rep), path(dna), path(rna)
    val(intersect)
    val(minDna)
    val(minRna)
    path(code, stageAs: 'count-src/*')
    output:
    tuple val(cond), val(rep), path("${cond}_${rep}_counts.csv")
    script:
    def joinOption = intersect.toString().toBoolean() ? '--merge-intersect' : ''
    """
    python count-src/merge_counts.py DNA ${arg(dna)} ${arg(rna)} ${arg("${cond}_${rep}_counts.csv")} ${minDna} ${minRna} ${joinOption}
    """
}

process final_merge {
    tag "${cond}"
    label 'longtime'
    publishDir path: { "${params.outdir}/${cond}" }, mode: 'copy'
    input:
    tuple val(cond), val(replicates), path(tables)
    path(code, stageAs: 'count-src/*')
    output:
    tuple val(cond), path("${cond}_count.csv")
    script:
    def inputs = replicates.indices.collect { i -> "--counts ${arg(replicates[i])} ${arg(tables[i])}" }.join(' ')
    """
    python count-src/merge_all.py --condition ${arg(cond)} --output ${arg("${cond}_count.csv")} ${inputs}
    """
}

process final_label {
    tag "${cond}"
    label 'shorttime'
    publishDir path: { "${params.outdir}/${cond}" }, mode: 'copy'
    input:
    tuple val(cond), path(table)
    path(design)
    path(association)
    val(bcLength)
    path(code, stageAs: 'count-src/*')
    output:
    tuple val(cond), path("${cond}_final_labeled_counts.txt")
    script:
    """
    python count-src/label_final_count_mat.py ${arg(table)} ${arg(association)} ${arg("${cond}_final_labeled_counts.txt")} ${arg(design)} ${bcLength}
    """
}

process generate_mpranalyze_inputs {
    tag "${cond}"
    label 'shorttime'
    publishDir path: { "${params.outdir}/${cond}" }, mode: 'copy'
    input:
    tuple val(cond), path(table)
    path(code, stageAs: 'count-src/*')
    output:
    path("rna_counts.tsv")
    path("dna_counts.tsv")
    path("rna_annot.tsv")
    path("dna_annot.tsv")
    script:
    """
    python count-src/mpranalyze_compiler.py ${arg(table)}
    """
}

workflow {
    if (params.containsKey('h') || params.containsKey('help')) {
        helpMessage()
        exit(0)
    }
    def sheet = params.containsKey('e') ? params.e : params.get('experimentFile', params.get('experiment-file', null))
    if (!sheet) error('Experiment file not specified with --e or --experiment-file')
    if (!params.containsKey('dir') || !file(params.dir).isDirectory()) error('--dir must name a FASTQ directory')
    def root = file(params.dir)
    def design = params.get('design', null)
    def association = params.get('association', null)
    def labels = params.get('labels', null)
    def noUmi = params.get('noUmi', params.get('no-umi', false)).toString().toBoolean()
    def mpranalyze = params.get('mpranalyze', false).toString().toBoolean()
    def intersect = params.get('merge_intersect', false)
    def thresh = params.get('thresh', 10)
    def minDna = params.get('minDnaCounts', params.get('min-dna-counts', 0))
    def minRna = params.get('minRnaCounts', params.get('min-rna-counts', 0))
    def bcLength = params.get('bcLength', params.get('bc-length', 15))
    def umiLength = params.get('umiLength', params.get('umi-length', 10))
    if ((design && !association) || (!design && association) || (mpranalyze && !design))
        error('--design and --association must be supplied together and are required for --mpranalyze')
    if (![minDna, minRna, thresh].every { v -> v.toString() ==~ /[0-9]+/ })
        error('Minimum counts and --thresh must be nonnegative integers')
    if (!(bcLength.toString() ==~ /[1-9][0-9]*/)) error('Barcode length must be a positive integer')
    if (!noUmi && !(umiLength.toString() ==~ /[1-9][0-9]*/)) error('UMI length must be a positive integer')
    if (![true, false].any { value -> value.toString() == intersect.toString().toLowerCase() })
        error('--merge_intersect must be true or false')
    def experiment = file(sheet, checkIfExists: true)
    def des = design ? file(design, checkIfExists: true) : []
    def assoc = association ? file(association, checkIfExists: true) : []
    def lab = labels ? file(labels, checkIfExists: true) : []

    samples = channel.value(experiment).splitCsv(header: true).toList().flatMap { rows ->
        if (rows.isEmpty()) error('Empty experiment sheet')
        def seen = [] as Set
        def columns = ['DNA_BC_F', 'DNA_BC_R', 'RNA_BC_F', 'RNA_BC_R']
        if (!noUmi) columns += ['DNA_UMI', 'RNA_UMI']
        def missing = (['Condition', 'Replicate'] + columns).findAll { key -> !rows[0].containsKey(key) }
        if (missing) error("Experiment sheet missing columns: ${missing.join(', ')}")
        rows.each { row ->
            if (!row.Condition || !row.Replicate || !seen.add([row.Condition, row.Replicate]))
                error("Missing or duplicate condition/replicate: ${row.Condition}/${row.Replicate}")
            if ([row.Condition, row.Replicate].any { value ->
                value in ['.', '..'] || value.contains('/') || value.contains('\\') || value ==~ /(?s).*\p{Cntrl}.*/
            }) error("Condition and replicate must be single directory names: ${row.Condition}, ${row.Replicate}")
            columns.each { column ->
                if (!row[column] || !root.resolve(row[column]).isFile())
                    error("Missing ${column} FASTQ for ${row.Condition}/${row.Replicate}: ${row[column]}")
            }
        }
        return rows.collectMany { row ->
            ['DNA', 'RNA'].collect { type ->
                tuple(row.Condition, row.Replicate, type, root.resolve(row["${type}_BC_F"]),
                      root.resolve(row["${type}_BC_R"]), noUmi ? [] : root.resolve(row["${type}_UMI"]))
            }
        }
    }

    raw_counts(samples, bcLength, noUmi ? 1 : umiLength, helpers(['count_barcode_reads.py', 'MergeTrimReads.py']))
    pairs = raw_counts.out.counts.groupTuple(by: [0,1], size: 2).map { cond, rep, types, counts ->
        tuple(cond, rep, counts[types.indexOf('DNA')], counts[types.indexOf('RNA')])
    }
    dna_rna_merge_counts(pairs, minDna, minRna)
    if (mpranalyze) {
        dna_rna_mpranalyze_merge(pairs, intersect, minDna, minRna, helpers(['merge_counts.py']))
        final_merge(dna_rna_mpranalyze_merge.out.groupTuple(by: 0), helpers(['merge_all.py']))
        final_label(final_merge.out, des, assoc, bcLength, helpers(['label_final_count_mat.py', 'count_assignments.py']))
        generate_mpranalyze_inputs(final_label.out, helpers(['mpranalyze_compiler.py']))
    } else if (association) {
        dna_rna_merge(pairs, des, assoc, intersect, bcLength, minDna, minRna, helpers(['merge_label.py', 'count_assignments.py']))
        summarize_replicates(dna_rna_merge.out.groupTuple(by: 0), lab, thresh, helpers(['summarize_replicates.py']))
    }
}
