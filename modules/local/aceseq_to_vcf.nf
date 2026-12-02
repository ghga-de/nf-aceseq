process ACESEQ_TO_VCF {
    tag "$meta.id"
    label 'process_single'

    conda     (params.enable_conda ? "" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://kubran/odcf_aceseqcalling:v5':'kubran/odcf_aceseqcalling:v5' }"

    input:
    tuple val(meta), path(tables)   // *_most_important_info*.txt, one per purity/ploidy solution
    tuple path(fasta), path(fai)
    path(chrlength)

    output:
    tuple val(meta), path("*.vcf.gz"), path("*.vcf.gz.tbi"), emit: vcf
    path  "versions.yml"                                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    for table in ${tables}; do
        name=\$(basename \$table .txt)
        aceseq2vcf.py \\
            --input  \$table \\
            --output \${name}.vcf \\
            --genome $chrlength \\
            --sample $prefix \\
            --fasta  $fasta \\
            --fai    $fai \\
            $args
        bgzip -f \${name}.vcf
        tabix -f -p vcf \${name}.vcf.gz
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python2.7 --version 2>&1 | sed 's/Python //g')
        tabix: \$(echo \$(tabix -h 2>&1) | sed 's/^.*Version: //; s/ .*\$//')
    END_VERSIONS
    """

}
