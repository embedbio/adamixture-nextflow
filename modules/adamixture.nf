// VCF/BCF -> PLINK bed holding only the panel's SNPs, under the panel's chromosome names and SNP IDs.
process VCF_TO_PANEL_BED {

    tag "${id}"
    container 'quay.io/biocontainers/plink2:2.0.0b1.post4--hea6131b_0'
    publishDir "${params.outdir}/qc", mode: 'copy', pattern: '*.snp_overlap.tsv'

    input:
    tuple val(id), path(variants)
    path samples,     stageAs: 'samples.txt'
    path panel_bim,   stageAs: 'panel.bim'
    path pruned_snps, stageAs: 'pruned_snps.txt'
    path chrom_map,   stageAs: 'chrom_map.csv'

    output:
    tuple val(id), path("${id}.batch.bed"), path("${id}.batch.bim"), path("${id}.batch.fam"), path('snps.txt'), emit: bed
    path "${id}.snp_overlap.tsv", emit: overlap

    script:
    def species = params.plink_species ? "--${params.plink_species}" : ''
    def format  = variants.name ==~ /.*\.vcf(\.gz)?/ ? '--vcf' : '--bcf'
    def keep    = samples ? '--keep keep.txt' : ''
    def common  = "${species} --allow-extra-chr --threads ${task.cpus} --memory ${(task.memory.toMega() * 0.85) as long}"
    """
    if [ -n "${keep}" ]; then
        # One sample ID per line (first column), written as FID IID to match --double-id
        tr -d '\\r' < samples.txt | awk 'NF { print \$1, \$1 }' > keep.txt
    fi

    plink2 ${common} ${format} ${variants} ${keep} \\
        --double-id \\
        --not-chr X \\
        --snps-only just-acgt \\
        --max-alleles 2 \\
        --make-bed \\
        --out all_snps

    if [ -n "${keep}" ]; then
        awk 'NR == FNR { found[\$2]; next } !(\$2 in found) { print "WARNING: requested sample not in the input: " \$2 }' \
            all_snps.fam keep.txt >&2
    fi

    # Writes harmonised.bim, snps.txt and the overlap table; fails if the overlap is too low
    harmonise_snps.sh all_snps.bim panel.bim "${pruned_snps ? 'pruned_snps.txt' : ''}" "${chrom_map ? 'chrom_map.csv' : ''}" \\
        ${params.min_snp_overlap} ${id}.snp_overlap.tsv

    plink2 ${common} --bed all_snps.bed --bim harmonised.bim --fam all_snps.fam \\
        --extract snps.txt \\
        --make-bed \\
        --out ${id}.batch

    rm all_snps.bed
    """

    stub:
    """
    touch ${id}.batch.{bed,bim,fam} snps.txt ${id}.snp_overlap.tsv
    """
}

// Batch samples whose ID is already in the panel are dropped (and listed): --bmerge would
// collapse the two copies into one sample. The panel itself is never modified.
process MERGE_WITH_REF_PANEL {

    tag "${id}"
    // PLINK 1.9: plink2 --pmerge can't add samples to an existing fileset
    container 'quay.io/biocontainers/plink:1.90--hb500b64_0'
    publishDir "${params.outdir}/qc", mode: 'copy', pattern: '*.in_ref_panel_dropped.txt'

    input:
    tuple val(id), path('batch.bed'), path('batch.bim'), path('batch.fam'), path('snps.txt')
    tuple path('panel.bed'), path('panel.bim'), path('panel.fam'), path('panel.pop')

    output:
    tuple val(id), path("${id}.merged.{bed,bim,fam,pop}"),                emit: merged
    tuple val(id), path("${id}.merged.fam"), path("${id}.merged.pop"),    emit: labels
    path "${id}.in_ref_panel_dropped.txt",                                emit: dropped

    script:
    def species = params.plink_species ? "--${params.plink_species}" : ''
    def common  = "${species} --allow-extra-chr --threads ${task.cpus} --memory ${(task.memory.toMega() * 0.85) as long}"
    def dropped = "${id}.in_ref_panel_dropped.txt"
    """
    tr -d '\\r' < panel.pop | awk 'NF { print \$1 }' > panel_labels.txt
    n_ref=\$(awk 'END { print NR }' panel.fam)
    n_lab=\$(awk 'END { print NR }' panel_labels.txt)
    if [ "\$n_ref" -ne "\$n_lab" ]; then
        echo "ERROR: the panel .fam has \$n_ref samples but its .pop has \$n_lab labels" >&2
        exit 1
    fi
    if grep -qx -e '-' panel_labels.txt; then
        echo "ERROR: every panel sample needs a population label; the .pop contains '-'" >&2
        exit 1
    fi
    awk 'seen[\$2]++ { print "ERROR: duplicate panel sample ID " \$2 > "/dev/stderr"; bad = 1 } END { exit bad }' panel.fam

    awk 'NR == FNR { ref[\$2]; next } \$2 in ref { print \$1, \$2 }' panel.fam batch.fam > ${dropped}
    n_batch=\$(awk 'END { print NR }' batch.fam)
    n_drop=\$(awk 'END { print NR }' ${dropped})
    if [ "\$n_drop" -eq "\$n_batch" ]; then
        echo "ERROR: every batch sample is already in the reference panel" >&2
        exit 1
    fi

    batch=batch
    if [ "\$n_drop" -gt 0 ]; then
        echo "WARNING: dropping \$n_drop batch sample(s) already in the panel, see ${dropped}" >&2
        plink ${common} --bfile batch --remove ${dropped} --make-bed --out batch_new
        batch=batch_new
    fi

    # --indiv-sort 0 keeps the panel samples first
    plink ${common} --bfile panel --bmerge \$batch --extract snps.txt --indiv-sort 0 --make-bed --out ${id}.merged

    # One label per merged sample, looked up by ID: population, or "-" for batch samples
    paste panel_labels.txt panel.fam \\
        | awk 'NR == FNR { pop[\$3] = \$1; next } { print (\$2 in pop) ? pop[\$2] : "-" }' - ${id}.merged.fam \\
        > ${id}.merged.pop

    n_merged=\$(awk 'END { print NR }' ${id}.merged.fam)
    n_expect=\$((n_ref + n_batch - n_drop))
    if [ "\$n_merged" -ne "\$n_expect" ]; then
        echo "ERROR: merged set has \$n_merged samples, expected \$n_expect" >&2
        exit 1
    fi
    """

    stub:
    """
    touch ${id}.merged.{bed,bim,fam,pop} ${id}.in_ref_panel_dropped.txt
    """
}

process ADAMIXTURE_SUPERVISED {

    tag "${id}"
    container 'quay.io/biocontainers/adamixture:1.9.6--py312hfabe715_0'
    publishDir "${params.outdir}/adamixture", mode: 'copy'

    input:
    tuple val(id), path(plink_files)   // merged .bed/.bim/.fam/.pop

    output:
    tuple val(id), path("${id}.*.Q"),  emit: q
    path "${id}.*.P",                  emit: p
    path "${id}.*.png",                emit: plot
    path "${id}.merged.{fam,pop}",     emit: rows, includeInputs: true   // sample and label of each .Q row

    script:
    """
    export MPLCONFIGDIR="\$PWD/.matplotlib"

    adamixture-supervised \\
        --data_path ${id}.merged.bed \\
        --labels ${id}.merged.pop \\
        --name ${id} \\
        --save_dir . \\
        -s ${params.seed} \\
        -t ${task.cpus} \\
        --plot png 300 ${params.adamixture_args ?: ''}
    """

    stub:
    """
    touch ${id}.3.{Q,P,png}
    """
}

// .Q -> CSV of the batch samples, with the population names as column headers.
process LABEL_RESULTS {

    tag "${id}"
    container 'quay.io/biocontainers/adamixture:1.9.6--py312hfabe715_0'   // for its Python
    publishDir params.outdir, mode: 'copy'

    input:
    tuple val(id), path(q), path(fam), path(pop)

    output:
    path "${id}.ancestry.csv", emit: csv

    script:
    """
    label_results.py ${q} ${fam} ${pop} ${id}.ancestry.csv
    """

    stub:
    """
    touch ${id}.ancestry.csv
    """
}
