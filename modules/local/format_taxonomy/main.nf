process FORMAT_TAXONOMY {
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/73/739a65cef3554bd727c1a6467e12d7bda4b52b94c035fcb6fa333e15c3ecb8aa/data' :
        'community.wave.seqera.io/library/bash_coreutils_findutils_gawk_pruned:63fbf75c749fd019' }"

    input:
    tuple val(db_key), path(database)

    output:
    tuple val(db_key), path( "*assignTaxonomy.fna*" ), emit: assigntax
    tuple val(db_key), path( "*addSpecies.fna*")     , emit: addspecies
    path( "ref_taxonomy.*.txt")                      , emit: ref_tax_info
    path "versions.yml"                              , emit: versions_format_taxonomy, topic: versions

    script:
    def suffix = db_key.replace('=','_').replace('.','_')
    def max_strings = task.ext.max_taxonomy_strings ?: 65535
    def taxlevels = (params.dada_ref_databases[db_key]["taxlevels"] ?: "Kingdom,Phylum,Class,Order,Family,Genus,Species").tokenize(",")
    def genus_rank = taxlevels.indexOf("Genus") + 1
    """
    ${params.dada_ref_databases[db_key]["fmtscript"]} \\

    species_note=""
    # assignTaxonomy() returns wrong taxa without an error past 65,535 distinct headers (https://github.com/benjjneb/dada2/issues/2222).
    # Counted as assignTaxonomy() does: in UNITE (fungi/eukaryote) headers, only the fifth |-separated field is the taxonomy.
    n_strings=\$(gunzip -cf *assignTaxonomy.fna* | grep '^>' | sed -E '/FU\\|re[pf]s/s/^>([^|]*\\|){4}([^|]*).*/>\\2/' | sort -u | wc -l)
    if [ \$n_strings -gt ${max_strings} ] && [ ${genus_rank} -gt 0 ]; then
        taxref_reformat_dada2_genus.sh ${genus_rank} *assignTaxonomy.fna*
        species_note="Species removed from the assignTaxonomy headers: \$n_strings distinct headers, more than the ${max_strings} that DADA2 assignTaxonomy handles correctly.\\n"
    fi

    #Giving out information
    echo -e "--dada_ref_taxonomy: ${db_key}\\n" >ref_taxonomy.${suffix}.txt
    echo -e "Title: ${params.dada_ref_databases[db_key]["title"]}\\n" >>ref_taxonomy.${suffix}.txt
    echo -e "Citation: ${params.dada_ref_databases[db_key]["citation"]}\\n" >>ref_taxonomy.${suffix}.txt
    echo -ne "\$species_note" >>ref_taxonomy.${suffix}.txt
    echo "All entries: ${params.dada_ref_databases[db_key]}" >>ref_taxonomy.${suffix}.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bash: \$(echo \"\$BASH_VERSION\")
        sed: "\$(sed --version 2>&1 | sed -n 1p | sed 's/sed (GNU sed) //')"
    END_VERSIONS
    """

    stub:
    def suffix = db_key.replace('=','_').replace('.','_')
    """
    echo "" | gzip > ${suffix}-assignTaxonomy.fna.gz
    echo "" | gzip > ${suffix}-addSpecies.fna.gz
    echo -e "--dada_ref_taxonomy: ${db_key}" > ref_taxonomy.${suffix}.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bash: stub
    END_VERSIONS
    """
}
