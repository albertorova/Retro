process CRAM2BAM {
    tag "${name}"
    container '/home/longseqservice/pruebas_alberto/cosas/singularity/bio_latest.sif'

    input:
    tuple val(name), path(cram)

    output:
    tuple val(name), path("${name}.bam"), emit: output

    script:
    """
    samtools view -@ ${task.cpus} -T ${params.reference_genome} -b -o ${name}.bam ${cram}
    """
}


process SORT_BAM {
    tag "${name}"
    container '/home/longseqservice/pruebas_alberto/cosas/singularity/bio_latest.sif'

    input:
    tuple val(name), path(bam)

    output:
    tuple val(name), path("${name}_RANGE.bam"), emit: output

    script:
    """
    samtools sort -@ ${task.cpus} -o ${name}_RANGE.bam ${bam}
    """
}

process INDEX_BAM {
    tag "${name}"
    container '/home/longseqservice/pruebas_alberto/cosas/singularity/bio_latest.sif'

    input:
    tuple val(name), path(bam)

    output:
    tuple val(name), path(bam), path("${bam}.bai"), emit: output
    path(bam), emit: bams
    path("${bam}.bai"), emit: bais

    script:
    """
    samtools index -@ ${task.cpus} ${bam}
    """
}


process run_cutesv {
    tag "${name}"
    conda "/home/longseqservice/mambaforge/envs/cutesv_env"

    input:
    tuple val(name), path(bam), path(bai)

    output:
    tuple val(name), path("${name}.cutesv.unproc.vcf"), emit: output

    script:
    """
    cuteSV -t ${task.cpus} \\
      --max_cluster_bias_INS 100 -s2 -L -1 \\
      --report_readid --diff_ratio_merging_INS 0.3 \\
      --max_cluster_bias_DEL 100 --diff_ratio_merging_DEL 0.3 \\
      ${bam} ${params.reference_genome} ${name}.cutesv.withseq.vcf ./


    cat ${name}.cutesv.withseq.vcf | \\
      gawk -v OFS='\\t' \\
      '{
        if (substr(\$0, 1, 1) == "#") {
          print
        } else {
          match(\$8, /SVTYPE=([^;]+)/, a);
          if (a[1] == "INS" || a[1] == "BND") {
            print
          } else {
            \$5 = "<" a[1] ">";
            \$4 = "N";
            print
          }
        }
      }' > ${name}.cutesv.unproc.vcf
    """
}

process run_sniffles2 {
    tag "${name}"
    conda "/home/longseqservice/mambaforge/envs/sniffles"

    input:
    tuple val(name), path(bam), path(bai)

    output:
    tuple val(name), path("${name}.sniffles2.vcf"), emit: output

    script:
    """
    sniffles --threads ${task.cpus} --output-rnames --reference ${params.reference_genome} --input ${bam} --vcf ${name}.sniffles2.vcf
    """
}

process process_cutesv {
    tag "${name}"
    container '/home/longseqservice/pruebas_alberto/cosas/singularity/bio_latest.sif'

    input:
    tuple val(name), path(unproc_vcf)
    path fix

    output:
    tuple val(name), path("${name}.cutesv.vcf.gz"), emit: output

    script:
    """
    cat ${unproc_vcf} | \\
    gawk -v OFS='\\t' '{
      if (substr(\$0, 1, 1) == "#") {
        print
      } else {
        match(\$8, /RE=([0-9]+)/, a);
        if (a[1] >= ${params.minimumReadSupport}) {
          print
        }
      }
    }' | \\
    python3 ${fix} | \\

    bcftools sort -O z -o ${name}.cutesv.vcf.gz

    bcftools index ${name}.cutesv.vcf.gz
    """
}


process process_sniffles2 {
    tag "${name}"
    container '/home/longseqservice/pruebas_alberto/cosas/singularity/bio_latest.sif'

    input:
    tuple val(name), path(vcf_in)
    path fix

    output:
    tuple val(name), path("${name}.sniffles2.vcf.gz"), emit: output

    script:
    """
    cat ${vcf_in} | \\
    gawk -v OFS='\\t' '{
      if (substr(\$0,1,1) == "#") {
        print
      } else {
        match(\$8, /SVTYPE=([^;]+)/, a)
        if (a[1] == "INS" || a[1] == "BND") {
          print
        } else {
          \$5 = "<" a[1] ">"
          \$4 = "N"
          print
        }
      }
    }' | \\
    gawk -v OFS='\\t' '{
      if (substr(\$0,1,1) == "#") {
        print
      } else {
        match(\$8, /SUPPORT=([0-9]+)/, a)
        if ((a[1]+0) >= ${params.minimumReadSupport}) {
          print
        }
      }
    }' | \\
    gawk -v OFS='\\t' '{
      if (substr(\$0,1,1) == "#") {
        sub(/SUPPORT,/, "RE,", \$0)
        print
      } else {
        sub(/SUPPORT=/, "RE=", \$8)
        print
      }
    }' | \\
    python3 ${fix} | \\

    bcftools sort -O z -o ${name}.sniffles2.vcf.gz

    bcftools index ${name}.sniffles2.vcf.gz
    """
}


process run_survivor_intrasample {
    tag "$name"
    conda "${params.env_base}"

    input:
    tuple val(name), path(vcf1), path(vcf2)

    output:
    tuple val(name), path("${name}.merged.survivor.ungenotyped.vcf"), emit: output

    script:
    """
    surpyvor merge --variants ${vcf1} ${vcf2} \\
      -d ${params.survivorInsertionDistanceLimitIntraPatient} \\
      -c 1 \\
      -l 1 \\
      -o ${name}.merged.survivor.ungenotyped.vcf
    """
}

process assemblyAlleles_cutesv {
    tag "${name}"
    conda "${params.env_base}"

    input:
    tuple val(name), path(vcf), path(bam), path(bai)

    output:
    tuple val(name), path("${name}.cutesv.polished.vcf.gz"), path("${name}.cutesv.polished.vcf.gz.csi"), emit: output

    script:
    """
    python3 ${params.getGA} \\
      ${vcf} \\
      ${bam} \\
      ${name}.cutesv.polished.vcf ${task.cpus}

    bcftools sort ${name}.cutesv.polished.vcf -O z -o ${name}.cutesv.polished.vcf.gz
    bcftools index ${name}.cutesv.polished.vcf.gz
    """
}


process assemblyAlleles_sniffles2 {
    tag "${name}"
    conda "${params.env_base}"

    input:
    tuple val(name), path(vcf), path(bam), path(bai)

    output:
    tuple val(name), path("${name}.sniffles2.polished.vcf.gz"), path("${name}.sniffles2.polished.vcf.gz.csi"), emit: output

    script:
    """
    python3 ${params.getGA} \\
      ${vcf} \\
      ${bam} \\
      ${name}.sniffles2.polished.vcf ${task.cpus}

    bcftools sort ${name}.sniffles2.polished.vcf -O z -o ${name}.sniffles2.polished.vcf.gz
    bcftools index ${name}.sniffles2.polished.vcf.gz
    """
}


process merge_insertions_intrapatient {
    tag "${name}"
    conda "${params.env_base}"

    input:
    tuple val(name), path(vcf1), path(csi1), path(vcf2), path(csi2)

    output:
    tuple val(name), path("${name}.merged.both.ungenotyped.vcf"), emit: output

    script:
    """
    python3 ${params.merge_script} \\
      -samples cuteSV sniffles2 \\
      -vcf ${vcf1} ${vcf2} \\
      -o ${name}.merged.both.ungenotyped.vcf \\
      -d ${params.insertionDistanceLimitIntraPatient}
    """
}


process create_mosdepth_bed_del {
    tag "$name"
    conda "${params.env_base}"

    input:
    tuple val(name), path(vcf)

    output:
    tuple val(name), path("${name}.del.bed"), emit:output

    script:
    """
    python3 ${params.bedMosdepth} \\
      --vcf $vcf \\
      --out ${name}.del.bed \\
      --svtype DEL
    """
}

process create_mosdepth_bed_ins {
    tag "${name}"
    conda "${params.env_base}"

    input:
    tuple val(name), path(vcf)

    output:
    tuple val(name), path("${name}.ins.bed"), emit: output

    script:
    """
    python3 ${params.bedMosdepth} \\
        --vcf ${vcf} \\
        --out ${name}.ins.bed \\
        --svtype INS
    """
}

process mosdepth_for_genotyping_del {
    tag "$name"
    conda "${params.env_base}"

    input:
    tuple val(name), path(bed), path(bam), path(bai)

    output:
    tuple val(name), path("${name}.del.regions.bed.gz"), emit:output

    script:
    """
    mosdepth -t ${task.cpus} -Q 20 -n -b ${bed} ${name}.del ${bam}
    """
}

process mosdepth_for_genotyping_ins {
    tag "${name}"
    conda "${params.env_base}"

    input:
    tuple val(name), path(bed), path(bam), path(bai)

    output:
    tuple val(name), path("${name}.ins.regions.bed.gz"), emit: output

    script:
    """
    mosdepth -t ${task.cpus} -Q 20 -n -b ${bed} ${name}.ins ${bam}
    """
}

process genotype_del {
    tag "$name"
    conda "${params.env_base}"

    input:
    tuple val(name), path(vcf), path(coverage)

    output:
    tuple val(name), path("${name}.merged.survivor.vcf"), emit:output

    script:
    """
    python3 ${params.genotypeScript} \\
      --vcf $vcf \\
      --coverage $coverage \\
      --out ${name}.merged.survivor.vcf \\
      --svtype DEL
    """
}

process genotype {
    tag "${name}"
    conda "${params.env_base}"

    input:
    tuple val(name), path(coverage), path(vcf)

    output:
    tuple val(name), path("${name}.merged.both.vcf"), emit: output

    script:
    """
    python3 ${params.genotypeScript} \
        --coverage ${coverage} \
        --vcf ${vcf} \
        --out ${name}.merged.both.vcf
    """
}

process sort_index_vcf_del {
    tag "${name}"
    conda "${params.env_base}"

    input:
    tuple val(name), path(vcf)

    output:
    tuple val(name), path("${name}.merged.survivor.vcf.gz"), path("${name}.merged.survivor.vcf.gz.csi"), emit:output

    script:
    """
    bcftools sort -O z -o ${name}.merged.survivor.vcf.gz ${vcf}
    bcftools index ${name}.merged.survivor.vcf.gz
    """
}

process run_survivor_intersample {
    tag "${params.allPrefix}"
    conda "${params.env_base}"

    input:
    val(names)
    path(vcfs)
    path(csis)

    output:
    path("${params.allPrefix}.merged.survivor.vcf.gz"), emit: output

    script:
    """
      > survivor_intrasample.txt

      for vcf in *.vcf.gz; do
        name=\$(basename \$vcf .vcf.gz)
        outvcf=\${name}.vcf
        bcftools view -O v -o \$outvcf \$vcf
        echo \$outvcf >> survivor_intrasample.txt
      done

    SURVIVOR merge survivor_intrasample.txt ${params.survivorInsertionDistanceLimitInterPatient} 1 1 -1 -1 1 ${params.allPrefix}.merged.survivor.vcf

    python ${params.fixScript} < ${params.allPrefix}.merged.survivor.vcf | \

    bcftools sort -O z -o ${params.allPrefix}.merged.survivor.vcf.gz

    bcftools index ${params.allPrefix}.merged.survivor.vcf.gz
    """

}

process sort_index_vcf {
    tag "${name}"
    conda "${params.env_base}"

    input:
    tuple val(name), path(vcf)

    output:
    tuple val(name), path("${name}.merged.both.vcf.gz"), path("${name}.merged.both.vcf.gz.csi"), emit: output

    script:
    """
    bcftools sort -O z -o ${name}.merged.both.vcf.gz $vcf
    bcftools index ${name}.merged.both.vcf.gz
    """
}

process get_deletions {
    tag "$params.allPrefix"
    conda "${params.env_base}"

    input:
    path(vcf)

    output:
    path("${params.allPrefix}.me.deletions.vcf.gz"), emit: output

    script:
    """
    python ${params.getDEL} \
        ${vcf} \
        ${params.repBed} \
        ${params.allPrefix}.me.deletions.temp.vcf.gz

    bcftools sort ${params.allPrefix}.me.deletions.temp.vcf.gz -O z -o ${params.allPrefix}.me.deletions.vcf.gz
    bcftools index ${params.allPrefix}.me.deletions.vcf.gz
    """
}

process merge_insertions_interpatient {
    tag "${params.allPrefix}"
    conda "${params.env_base}"

    input:
    val(interpatient_names)
    path(interpatient_vcfs)
    path(interpatient_csi)

    output:
    path("${params.allPrefix}.merged.vcf.gz"), emit: output

    script:
    """
    python3 ${params.mergeScript} \\
      -samples ${interpatient_names.join(' ')} \\
      -vcf ${interpatient_vcfs.collect { it.getName() }.join(' ')} \\
      -o ${params.allPrefix}.merged.temp.vcf \\
      -d ${params.insertionDistanceLimitInterPatient}

    bcftools sort ${params.allPrefix}.merged.temp.vcf -O z -o ${params.allPrefix}.merged.vcf.gz
    bcftools index ${params.allPrefix}.merged.vcf.gz
    """
}

process repeatmasker {
    tag "$params.allPrefix"
    conda "${params.env_base}"

    input:
    path(vcf)

    output:
    path("${params.allPrefix}.merged.rm.unproc.bed"), emit: output

    script:
    """
    python3 ${params.checkINS} \\
      ${vcf} \\
      . \\
      ${params.species} \\
      ${task.cpus}
    """
}


process svaf {
    tag "$params.allPrefix"
    conda "${params.env_base}"

    input:
    path(bed)

    output:
    path("${params.allPrefix}.merged.rm.bed"), emit: output

    script:
    """
    python3 ${params.svaf} \\
        --input_bed $bed \\
        --svaf_types ${params.svafTypes} \\
        --db_prefix svaf.db \\
        --output_fasta svaf.fa \\
        --output_blast svaf.blast6 \\
        --output_bed ${params.allPrefix}.merged.rm.bed
    """
}

process filter_rmbed {
    tag "$params.allPrefix"

    input:
    path(rmBed)

    output:
    path("${params.allPrefix}.merged.rm.filtered.bed"), emit: output

    script:
    """
    grep -E "^chr([[:digit:]]{1,2}|[XY])\t" $rmBed > ${params.allPrefix}.merged.rm.filtered.bed
    """
}

process analysis_preparatory {
    tag "${params.allPrefix}"
    conda "${params.r_env}"

    input:
    path bed
    path vcf
    val samples

    output:
    path "annotation.${params.allPrefix}.rds", emit: annotation
    path "annotatedInsertionsMin3.${params.allPrefix}.rds", emit: annotatedInsertionsMin3
    path "insertionsTable.${params.allPrefix}.rds", emit: insertionsTable
    path "allIns.rds", emit: allIns
    path "meDeletionsMin3.${params.allPrefix}.rds", emit: meDeletionsMin3

    script:
    """
    Rscript ${params.analysisPrep} \\
      --repeatMaskerBed $bed \\
      --repeatMaskerVcfDel $vcf \\
      --samples '${samples.join(",")}' \\
      --re ${params.minimumReadSupport} \\
      --out_annotation annotation.${params.allPrefix}.rds \\
      --out_annotatedInsertionsMin3 annotatedInsertionsMin3.${params.allPrefix}.rds \\
      --out_insertionsTable insertionsTable.${params.allPrefix}.rds \\
      --out_allIns allIns.rds \\
      --out_meDeletionsMin3 meDeletionsMin3.${params.allPrefix}.rds
    """
}

process analysis_genotyping {
    tag "${params.allPrefix}"
    conda "${params.r_env}"

    input:
    path insertionsTable
    path annotatedInsertionsMin3
    val samples

    output:
    path "genes.${params.allPrefix}.rds", emit: genes
    path "${params.allPrefix}.me.insertions.txt", emit: vcfBody
    path "${params.allPrefix}.me.insertions.lax.txt", emit: vcfBodyLax


    script:
    """
    Rscript ${params.analysisGeno} \\
      --insertionsTable $insertionsTable \\
      --annotatedInsertionsMin3 $annotatedInsertionsMin3 \\
      --samples '${samples.join(",")}' \\
      --out_genes genes.${params.allPrefix}.rds \\
      --out_vcfBody ${params.allPrefix}.me.insertions.txt \\
      --out_vcfBodyLax ${params.allPrefix}.me.insertions.lax.txt
    """
}

process analysis_enrichment {
    tag "${params.allPrefix}"
    conda "${params.r_env}"

    input:
    path dt
    val samples

    output:
    path "egoMF.rds", emit: egoMF, optional: true
    path "egoBP.rds", emit: egoBP, optional: true
    path "egoCC.rds", emit: egoCC, optional: true
    path "ncg.rds"  , emit: ncg  , optional: true
    path "do.rds"   , emit: dio   , optional: true

    script:
    """
    Rscript ${params.analysisEnrich} \\
      --genes $dt \\
      --samples '${samples.join(",")}' \\
      --plimit ${params.enrichmentSignificanceThreshold}
    """
}


process generate_vcf {
    tag "$params.allPrefix"
    conda "/home/longseqservice/mambaforge/envs/bcftools"

    publishDir "results/1-generate_vcf/", mode: 'copy'

    input:
    path vcfBody
    path vcfBodyLax

    output:
    path("${params.allPrefix}.te.vcf.gz"),         emit: vcf
    path("${params.allPrefix}.te.vcf.gz.csi"),     emit: vcf_index

    script:
    """
    cat ${params.headr} $vcfBody | bcftools sort -O z -o ${params.allPrefix}.te.vcf.gz
    bcftools index ${params.allPrefix}.te.vcf.gz

    cat ${params.headr} $vcfBodyLax | bcftools sort -O z -o ${params.allPrefix}.te.lax.vcf.gz
    bcftools index ${params.allPrefix}.te.lax.vcf.gz
    """
}

process te_range_bed {
    tag "$params.allPrefix"
    container '/home/longseqservice/pruebas_alberto/cosas/singularity/bio_latest.sif'

    input:
    path vcf
    path tbi

    output:
    path "${params.allPrefix}.range.bed", emit: output

    script:
    """
    bcftools query -f '%CHROM\t%POS\t%INFO/TE_SUBFAMILY\n' ${vcf} | \\
    awk -F'\t' 'BEGIN{OFS="\\t"} {start=\$2-1000; end=\$2+1000; if(start<0) start=0; print \$1, start, end, \$3}' \\
    > ${params.allPrefix}.range.bed
    """
}

process methylartist_range {
    tag "$params.allPrefix"
    container '/home/longseqservice/pruebas_alberto/cosas/singularity/bio_latest.sif'

    input:
    path bams
    path bais
    path bed
    path fasta
    path fai

    output:
    path("${params.allPrefix}.segmeth.range.tsv"), emit: output

    script:
    def bam_list = bams.collect{ it.toString() }.join(',')
    """
    methylartist segmeth \
        --bams ${bam_list} \
        --ref ${fasta} \
        --intervals ${bed} \
        --motif CG \
        --phased \
        --proc ${task.cpus} \
        --o ${params.allPrefix}.segmeth.range.tsv
    """
}

process te_bed {
    tag "$params.allPrefix"
    container '/home/longseqservice/pruebas_alberto/cosas/singularity/bio_latest.sif'

    publishDir "results/2-te_bed/", mode: 'copy'

    input:
    path(vcf)
    path(csi)
    path script

    output:
    path "${params.allPrefix}.te.bed", emit:output

    script:
    """
    bcftools query -f '%CHROM\t%POS\t%ALT\t%INFO/TE_SUBFAMILY\n' ${vcf} | awk -F'\t' '{print \$1"\t"\$2"\t"length(\$3)"\t"\$4}' > temp.bed

    python3 ${script} temp.bed out.bed

    awk '{OFS="\t"; print \$1, \$2, \$2 + \$3, \$3, \$4}' out.bed > ${params.allPrefix}.te.bed

    """
}


process consensus {
    tag "$params.allPrefix"
    container '/home/longseqservice/pruebas_alberto/cosas/singularity/bio_latest.sif'

    publishDir "results/3-consensuss", mode: 'copy'

    input:
    path vcf
    path csi
    path script
    path fasta
    path fai

    output:
    tuple path("${params.allPrefix}.fa"), path("${params.allPrefix}.fa.fai"), emit: output

    script:
    """
    bcftools query -f '%CHROM\t%POS\t%ALT\n' ${vcf} > ins.bed

    python3 ${script} -g ${fasta} -v ins.bed -o ${params.allPrefix}.fa

    samtools faidx ${params.allPrefix}.fa

    """
}

process bam2fastq {
    tag "${name}"
    container '/home/longseqservice/pruebas_alberto/cosas/singularity/bio_latest.sif'

    input:
    tuple val(name), path(bam), path(bai), path(bed)

    output:
    tuple val(name), path("${name}.te.fastq.gz"), emit: output

    //samtools view -@ ${task.cpus} -b -L ${bed} ${bam} | samtools fastq -T '*' -@ ${task.cpus} | gzip > ${name}.te.fastq.gz
    script:
    """
    samtools fastq -T '*' -@ ${task.cpus} ${bam} | gzip > ${name}.te.fastq.gz

    """
}

process realigned_bam {
    tag "${name}"
    container '/home/longseqservice/pruebas_alberto/cosas/singularity/bio_latest.sif'

    publishDir "results/4-realigned_bam", mode: 'copy'

    input:
    tuple path(fasta), path(fai), val(name), path(fastq)

    output:
    path("${name}_TE.bam"), emit: bams
    path("${name}_TE.bam.bai"), emit: bais

    script:
    """
    minimap2 \\
        -k17 -ax map-ont -y --secondary=no \\
        ${fasta} ${fastq} | \\
        samtools sort -@ ${task.cpus} -o ${name}_TE.bam

    samtools index -@ ${task.cpus} ${name}_TE.bam
    """
}

process methylartist_te {
    tag "$params.allPrefix"
    container '/home/longseqservice/pruebas_alberto/cosas/singularity/bio_latest.sif'

    publishDir "results/5-methylartist_te", mode: 'copy'

    input:
    path bams
    path bais
    path bed
    tuple path(fasta), path(fai)

    output:
    path("${params.allPrefix}.segmeth.te.tsv"), emit: output

    script:
    def bam_list = bams.collect{ it.toString() }.join(',')
    """
    methylartist segmeth \
        --bams ${bam_list} \
        --ref ${fasta} \
        --intervals ${bed} \
        --motif CG \
        --phased \
        --proc ${task.cpus} \
        --o ${params.allPrefix}.segmeth.te.tsv
    """
}

process generate_report {
    tag "${params.allPrefix}"
    conda "${params.r_env}"

    publishDir "results/6-report", mode: 'copy'

    input:
    path allIns
    path insertionsTable
    path annotatedInsertionsMin3
    path meDeletionsMin3
    path egoMF
    path egoBP
    path egoCC
    path dio
    path ncg
    path range
    path te

    output:
    path "report.oo.html", emit: report

    script:
    """
    cp ${params.reportScript} report.Rmd

    Rscript --vanilla -e '
        rmarkdown::render(
            input = "report.Rmd",
            output_file = "report.oo.html",
            quiet = TRUE,
            knit_root_dir = ".",
            params = list(
                allIns = "${allIns}",
                insertionsTable = "${insertionsTable}",
                annotatedInsertionsMin3 = "${annotatedInsertionsMin3}",
                meDeletionsMin3 = "${meDeletionsMin3}",
                egoMF = "${egoMF}",
                egoBP = "${egoBP}",
                egoCC = "${egoCC}",
                dio = "${dio}",
                ncg = "${ncg}",
                plimit = "${params.enrichmentSignificanceThreshold}",
                range = "${range}",
                te = "${te}"
            )
        )'
    """
}

