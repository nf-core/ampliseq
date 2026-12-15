/*
 * Taxonomic classification with SINTAX
 */

include { VSEARCH_SINTAX                } from '../../../modules/nf-core/vsearch/sintax/main'

include { FORMAT_TAXONOMY_SINTAX        } from '../../../modules/local/format_taxonomy_sintax/main'
include { FORMAT_TAXRESULTS_SINTAX      } from '../../../modules/local/format_taxresults_sintax/main'

workflow SINTAX_TAXONOMY_WF {
    take:
    ch_sintax_ref_taxonomy
    val_sintax_ref_taxonomy
    sintax_ref_taxonomy
    ch_fasta
    ch_full_fasta
    sintax_taxlevels

    main:
    //format taxonomy file
    FORMAT_TAXONOMY_SINTAX ( ch_sintax_ref_taxonomy, sintax_ref_taxonomy )
    ch_sintaxdb = FORMAT_TAXONOMY_SINTAX.out.db

    //set file prefix
    if (params.cut_its == "none") {
        ASV_tax_name = "ASV_tax_sintax.${val_sintax_ref_taxonomy}"
        ASV_tax_name2 = "ASV_tax_sintax.${val_sintax_ref_taxonomy}"
    } else {
        ASV_tax_name = "ASV_ITS_tax_sintax.${val_sintax_ref_taxonomy}"
        ASV_tax_name2 = "ASV_tax_sintax.${val_sintax_ref_taxonomy}"
    }

    //search taxonomy database with SINTAX
    ch_fasta_sintax =
        ch_fasta
            .map {
                fasta ->
                    def meta = [:]
                    meta.id = ASV_tax_name + ".raw"
                    [ meta, fasta ] }
    VSEARCH_SINTAX( ch_fasta_sintax, ch_sintaxdb )

    //convert SINTAX output to DADA2 like taxonomy table
    FORMAT_TAXRESULTS_SINTAX( VSEARCH_SINTAX.out.tsv, ch_full_fasta, ASV_tax_name2 + '.tsv', sintax_taxlevels, sintax_ref_taxonomy )
    ch_sintax_tax = FORMAT_TAXRESULTS_SINTAX.out.tsv

    emit:
    tax      = ch_sintax_tax
}
