#!/usr/bin/env nextflow
// Supervised ADAMIXTURE of the samples in a VCF/BCF against a labelled reference panel.

include { VCF_TO_PANEL_BED; MERGE_WITH_REF_PANEL; ADAMIXTURE_SUPERVISED; LABEL_RESULTS } from './modules/adamixture'

workflow {

    main:
    ['input', 'ref_panel', 'outdir'].each { name ->
        if ( !params[name] ) error "Missing required parameter: --${name}"
    }

    def species = ['cow', 'dog', 'horse', 'mouse', 'rice', 'sheep']
    if ( params.plink_species && !(params.plink_species in species) )
        error "--plink_species must be one of ${species.join(', ')}, or unset"

    def variants = file(params.input, checkIfExists: true)
    def id       = params.run_name ?: variants.name.replaceFirst(/\.(bcf|vcf)(\.gz)?$/, '')

    // Panel given as a PLINK prefix, or as the path of its .bed
    def prefix = params.ref_panel.toString().replaceFirst(/\.bed$/, '')
    def panel  = ['bed', 'bim', 'fam'].collect { ext -> file("${prefix}.${ext}", checkIfExists: true) }
    def pop    = file(params.ref_pop ?: "${prefix}.pop", checkIfExists: true)

    // Optional files: [] stages nothing
    def samples     = params.samples     ? file(params.samples, checkIfExists: true)     : []
    def pruned_snps = params.pruned_snps ? file(params.pruned_snps, checkIfExists: true) : []
    def chrom_map   = params.chrom_map   ? file(params.chrom_map, checkIfExists: true)   : []

    log.info """\
        ADAMIXTURE, supervised by a reference panel
          input       : ${params.input}
          ref_panel   : ${prefix}
          ref_pop     : ${pop}
          samples     : ${params.samples ?: 'all'}
          pruned_snps : ${params.pruned_snps ?: 'all panel SNPs'}
          chrom_map   : ${params.chrom_map ?: 'none'}
          outdir      : ${params.outdir}
        """.stripIndent()

    VCF_TO_PANEL_BED( tuple(id, variants), samples, panel[1], pruned_snps, chrom_map )

    MERGE_WITH_REF_PANEL( VCF_TO_PANEL_BED.out.bed, panel + [pop] )

    ADAMIXTURE_SUPERVISED( MERGE_WITH_REF_PANEL.out.merged )

    LABEL_RESULTS( ADAMIXTURE_SUPERVISED.out.q.join( MERGE_WITH_REF_PANEL.out.labels ) )
}
