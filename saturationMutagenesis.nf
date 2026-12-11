#!/usr/bin/env nextflow
// Modified in the ziczhang/MPRAflow maintenance fork.
// Saturation Mutagenesis Utility, originally by Max Schubach.
// https://github.com/shendurelab/MPRAflow

params.thresh = 10
params.pvalue = 1e-5

def helpMessage() {
    log.info """
    MPRAflow saturation mutagenesis
    nextflow run saturationMutagenesis.nf --dir counts --assignment variants.txt.gz --e experiment.csv

    --e, --experiment-file  CSV with Condition, Replicate and COUNTS columns
    --dir                  Directory containing the count files
    --assignment           Variant assignment file
    --outdir               Output directory (default outs)
    --thresh               Minimum observed barcodes for plotting (default 10)
    --pvalue               Plotting p-value cutoff (default 1e-5)
    --h, --help            Print this help message
    """.stripIndent()
}

process calc_assign_variantMatrix {
    publishDir path: { "${params.outdir}/${cond}/${rep}" }, mode: 'copy'
    label 'shorttime'

    input:
    path assignments
    tuple val(cond), val(rep), path(counts)
    path helper

    output:
    tuple val(cond), val(rep), val('VarMatrix'), path("${cond}_${rep}.VarMatrix.tsv.gz")

    script:
    """
    set -o pipefail
    python "$helper" -a "$assignments" "$counts" | gzip -c > "${cond}_${rep}.VarMatrix.tsv.gz"
    """
}

process calc_assign_variantMatrixWith1bpDel {
    publishDir path: { "${params.outdir}/${cond}/${rep}" }, mode: 'copy'
    label 'shorttime'

    input:
    path assignments
    tuple val(cond), val(rep), path(counts)
    path helper

    output:
    tuple val(cond), val(rep), val('VarMatrix1bpDel'), path("${cond}_${rep}.VarMatrix1bpDel.tsv.gz")

    script:
    """
    set -o pipefail
    python "$helper" -a "$assignments" "$counts" | gzip -c > "${cond}_${rep}.VarMatrix1bpDel.tsv.gz"
    """
}

process fitModel {
    publishDir path: { "${params.outdir}/${cond}/${rep}" }, mode: 'copy'
    label 'longtime'

    input:
    tuple val(cond), val(rep), val(type), path(matrix)
    path helper

    output:
    tuple val(cond), val(rep), val(type), path("${cond}_${rep}.${type}.ModelCoefficients.txt")

    script:
    """
    Rscript "$helper" "$matrix" "${cond}_${rep}.${type}.ModelCoefficients.txt"
    """
}

process summarizeVariantMatrix {
    publishDir path: { "${params.outdir}/${cond}/${rep}" }, mode: 'copy'
    label 'shorttime'

    input:
    tuple val(cond), val(rep), val(type), path(matrix)
    path helper

    output:
    tuple val(cond), val(rep), val(type), path("${matrix}.stats")

    script:
    """
    python "$helper" "$matrix"
    """
}

process statsWithCoefficient {
    publishDir path: { "${params.outdir}/${cond}/${rep}" }, mode: 'copy'
    label 'shorttime'

    input:
    tuple val(cond), val(rep), val(type), path(stats), path(model)

    output:
    tuple val(cond), val(rep), val(type), path("${cond}_${rep}.${type}.ModelCoefficientsVsStats.txt")

    script:
    """
    (
        echo -e "Position\\tBarcodes\\tDNA\\tRNA\\tCoefficient\\tStdError\\ttValue\\tpValue"
        join -t \$'\\t' <(sort "$stats") <(sed 's/^X//' "$model" | sort)
    ) > "${cond}_${rep}.${type}.ModelCoefficientsVsStats.txt"
    """
}

process plotCorrelation {
    publishDir path: { "${params.outdir}/${cond}" }, mode: 'copy'
    label 'shorttime'

    input:
    tuple val(cond), val(type), val(rep1), val(rep2), path(results1), path(results2)
    val thresh
    path helper

    output:
    tuple val(cond), val(type), path("${cond}.${type}.${rep1}_${rep2}.correlation.png")

    script:
    """
    python "$helper" "$results1" "$results2" "${cond}.${type}.Replicate_${rep1}" "${cond}.${type}.Replicate_${rep2}" "$thresh" "${cond}.${type}.${rep1}_${rep2}.correlation.png"
    """
}

process plotStatsWithCoefficient {
    publishDir path: { "${params.outdir}/${cond}/${rep}" }, mode: 'copy'
    label 'shorttime'

    input:
    tuple val(cond), val(rep), val(type), path(results)
    val thresh
    val pvalue
    path helper

    output:
    tuple val(cond), val(rep), val(type), path("${cond}.${type}.saturationMutagenesis.png")

    script:
    """
    Rscript "$helper" "$results" "${cond}_${rep}.${type}" "$thresh" "$pvalue" "${cond}.${type}.saturationMutagenesis.png"
    """
}

process fitModelCombined {
    publishDir path: { "${params.outdir}/${cond}" }, mode: 'copy'
    label 'longtime'

    input:
    tuple val(cond), val(type), val(reps), path(matrices)
    path helper

    output:
    tuple val(cond), val(type), path("${cond}.Combined.${type}.ModelCoefficients.txt")

    script:
    def files = matrices.collect { p -> "'${p}'" }.join(' ')
    def replicates = reps.collect { r -> "'${r}'" }.join(' ')
    """
    python "$helper" "${cond}.Combined.${type}.ModelCoefficients.txt" $files $replicates
    """
}

process combinedStats {
    publishDir path: { "${params.outdir}/${cond}" }, mode: 'copy'
    label 'shorttime'

    input:
    tuple val(cond), val(type), val(reps), path(stats)
    path helper

    output:
    tuple val(cond), val(type), path("${cond}.Combined.${type}.stats")

    script:
    def files = stats.collect { p -> "'${p}'" }.join(' ')
    """
    Rscript "$helper" "${cond}.Combined.${type}.stats" $files
    """
}

process statsWithCoefficientCombined {
    publishDir path: { "${params.outdir}/${cond}" }, mode: 'copy'
    label 'shorttime'

    input:
    tuple val(cond), val(type), path(stats), path(model)

    output:
    tuple val(cond), val(type), path("${cond}.Combined.${type}.ModelCoefficientsVsStats.txt")

    script:
    """
    (
        echo -e "Position\\tBarcodes\\tDNA\\tRNA\\tCoefficient\\tStdError\\ttValue\\tpValue"
        join -t \$'\\t' <(sort "$stats") <(sed 's/^X//' "$model" | sort)
    ) > "${cond}.Combined.${type}.ModelCoefficientsVsStats.txt"
    """
}

process plotStatsWithCoefficientCombined {
    publishDir path: { "${params.outdir}/${cond}" }, mode: 'copy'
    label 'shorttime'

    input:
    tuple val(cond), val(type), path(results)
    val thresh
    val pvalue
    path helper

    output:
    tuple val(cond), val(type), path("${cond}.Combined.${type}.saturationMutagenesis.png")

    script:
    """
    Rscript "$helper" "$results" "${cond}.Combined.${type}" "$thresh" "$pvalue" "${cond}.Combined.${type}.saturationMutagenesis.png"
    """
}

// Step 1: Sort paired replicate IDs and paths together within each condition and matrix type.
def groupedReplicates(inputRows) {
    return inputRows.groupTuple(by: [0, 2]).map { cond, reps, type, files ->
        def order = reps.indices.toList().sort { a, b -> reps[a] <=> reps[b] }
        tuple(cond, type, order.collect { i -> reps[i] }, order.collect { i -> files[i] })
    }
}

workflow {
    if (params.containsKey('h') || params.containsKey('help')) {
        helpMessage()
        exit(0)
    }
    def experiment = params.containsKey('e') ? params.e : params.get('experimentFile', null)
    if (!experiment) error('Specify the experiment CSV with --e or --experiment-file')
    if (!params.containsKey('dir') || !params.containsKey('assignment')) error('Both --dir and --assignment are required')
    def root = file(params.dir, checkIfExists: true)
    def assignment = file(params.assignment, checkIfExists: true)
    def seen = [] as Set
    samples = channel.fromPath(experiment, checkIfExists: true).splitCsv(header: true).map { row ->
        if (!row.Condition || !row.Replicate || !row.COUNTS || !seen.add([row.Condition, row.Replicate])) {
            error("Missing or duplicated condition/replicate, or missing COUNTS in experiment CSV: ${row}")
        }
        tuple(row.Condition, row.Replicate, file(root.resolve(row.COUNTS), checkIfExists: true))
    }
    def src = projectDir.resolve('src/satMut')
    simple = calc_assign_variantMatrix(assignment, samples, src.resolve('extractVariantMatrix.py'))
    indels = calc_assign_variantMatrixWith1bpDel(assignment, samples, src.resolve('extractVariantMatrixHandleIndels.py'))
    matrices = simple.mix(indels)

    stats = summarizeVariantMatrix(matrices, src.resolve('summarizeVariantMatrix.py'))
    models = fitModel(matrices, src.resolve('fitModel.R'))
    results = statsWithCoefficient(stats.join(models, by: [0, 1, 2], failOnMismatch: true))
    plotStatsWithCoefficient(results, params.thresh, params.pvalue, src.resolve('plotElements.R'))

    pairs = groupedReplicates(results).flatMap { cond, type, reps, files ->
        reps.indices.collectMany { i ->
            reps.indices.findAll { j -> j > i }.collect { j -> tuple(cond, type, reps[i], reps[j], files[i], files[j]) }
        }
    }
    plotCorrelation(pairs, params.thresh, src.resolve('plotCorrelation.py'))
    pooledModels = fitModelCombined(groupedReplicates(matrices), src.resolve('fitModelCombined.py'))
    pooledStats = combinedStats(groupedReplicates(stats), src.resolve('combineStats.R'))
    pooled = statsWithCoefficientCombined(pooledStats.join(pooledModels, by: [0, 1], failOnMismatch: true))
    plotStatsWithCoefficientCombined(pooled, params.thresh, params.pvalue, src.resolve('plotElements.R'))
}
