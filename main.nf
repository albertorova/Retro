nextflow.enable.dsl=2

include { CRAM2BAM ; SORT_BAM ; INDEX_BAM ; run_cutesv ; run_sniffles2 ; process_cutesv ; 
process_sniffles2 ; run_survivor_intrasample ; assemblyAlleles_cutesv ; assemblyAlleles_sniffles2 ; 
merge_insertions_intrapatient ; create_mosdepth_bed_del ; create_mosdepth_bed_ins ; mosdepth_for_genotyping_del ; 
mosdepth_for_genotyping_ins ; genotype_del ;  genotype ; sort_index_vcf_del ; run_survivor_intersample ;  
sort_index_vcf ; get_deletions ; merge_insertions_interpatient ; repeatmasker ; svaf ; filter_rmbed ; 
analysis_preparatory ; analysis_genotyping ; analysis_enrichment ; generate_vcf ; te_range_bed ; methylartist_range ; 
te_bed ; consensus ; bam2fastq ; realigned_bam ; methylartist_te ; generate_report } from './modules.nf'

workflow {

    Channel
    .fromPath(params.samplesheet)
    .splitCsv(header:true)
    .map { row -> tuple(row.sample, file(row.bam)) }
    .set { bam_input }

    Channel
    .fromPath(params.samplesheet)
    .splitCsv(header: true)
    .map { row -> row.sample }
    .toList()
    .set { all_samples }

    CRAM2BAM(bam_input)

    SORT_BAM(CRAM2BAM.out.output)

    INDEX_BAM(SORT_BAM.out.output)

    run_cutesv(INDEX_BAM.out.output)
    run_sniffles2(INDEX_BAM.out.output)

    process_cutesv(run_cutesv.out.output,params.fixScript)
    process_sniffles2(run_sniffles2.out.output,params.fixScript)
    
    process_sniffles2.out.output
    .join(process_cutesv.out.output)
    .set { survivor_intrasample_input }

    run_survivor_intrasample(survivor_intrasample_input)

    create_mosdepth_bed_del(run_survivor_intrasample.out.output)

    create_mosdepth_bed_del.out.output
    .join(INDEX_BAM.out.output)
    .set { mosdepth_del_input }

    mosdepth_for_genotyping_del(mosdepth_del_input)

    run_survivor_intrasample.out.output
    .join(mosdepth_for_genotyping_del.out.output)
    .set { genotype_del_input }

    genotype_del(genotype_del_input)

    sort_index_vcf_del(genotype_del.out.output)

    sort_index_vcf_del.out.output
    .map { name, vcf, csi -> name }
    .collect()
    .set { names_for_intersample }

    sort_index_vcf_del.out.output
    .map { name, vcf, csi -> vcf }
    .collect()
    .set { vcfs_for_intersample }

    sort_index_vcf_del.out.output
    .map { name, vcf, csi -> csi }
    .collect()
    .set { csis_for_intersample }

    run_survivor_intersample(names_for_intersample,vcfs_for_intersample,csis_for_intersample)  

    process_cutesv.out.output
    .join(INDEX_BAM.out.output)
    .set { input_cutesv_polish }

    assemblyAlleles_cutesv(input_cutesv_polish)

    process_sniffles2.out.output
    .join(INDEX_BAM.out.output)
    .set { input_sniffles_polish }

    assemblyAlleles_sniffles2(input_sniffles_polish)

    assemblyAlleles_cutesv.out.output
    .join(assemblyAlleles_sniffles2.out.output)
    .set { merged_insertions_input }

    merge_insertions_intrapatient(merged_insertions_input)

    create_mosdepth_bed_ins(merge_insertions_intrapatient.out.output)

    create_mosdepth_bed_ins.out.output
    .join(INDEX_BAM.out.output)
    .set { mosdepth_ins_input }

    mosdepth_for_genotyping_ins(mosdepth_ins_input)

    get_deletions(run_survivor_intersample.out.output)

    mosdepth_for_genotyping_ins.out.output
    .join(merge_insertions_intrapatient.out.output)
    .set { genotype_input }

    genotype(genotype_input)

    sort_index_vcf(genotype.out.output)

    sort_index_vcf.out.output
    .map { name, vcf, csi -> name }
    .collect()
    .set { name_intersample }

    sort_index_vcf.out.output
    .map { name, vcf, csi -> vcf }
    .collect()
    .set { vcf_intersample }

    sort_index_vcf.out.output
    .map { name, vcf, csi -> csi }
    .collect()
    .set { csi_intersample }

    merge_insertions_interpatient(name_intersample,vcf_intersample,csi_intersample)

    repeatmasker(merge_insertions_interpatient.out.output)

    svaf(repeatmasker.out.output)

    filter_rmbed(svaf.out.output)

    analysis_preparatory(filter_rmbed.out.output,get_deletions.out.output,all_samples)
  
    analysis_genotyping(analysis_preparatory.out.insertionsTable,analysis_preparatory.out.annotatedInsertionsMin3,all_samples)

    analysis_enrichment(analysis_genotyping.out.genes,all_samples)

    generate_vcf(analysis_genotyping.out.vcfBody,analysis_genotyping.out.vcfBodyLax)

    te_range_bed(generate_vcf.out.vcf,generate_vcf.out.vcf_index)

    INDEX_BAM.out.bams
    .collect() 
    .set { meth_range_bams }

    INDEX_BAM.out.bais
    .collect()   
    .set { meth_range_bais }

    methylartist_range(meth_range_bams,meth_range_bais,te_range_bed.out.output,params.reference_genome,params.reference_genome_index)

    te_bed(generate_vcf.out.vcf,generate_vcf.out.vcf_index,params.length_script)

    consensus(generate_vcf.out.vcf,generate_vcf.out.vcf_index,params.insert_script,params.reference_genome,params.reference_genome_index)

    INDEX_BAM.out.output
    .combine(te_bed.out)
    .set{ bam2fastq_input }

    bam2fastq(bam2fastq_input)

    consensus.out.output
    .combine(bam2fastq.out.output)
    .set{ realigned_input }

    realigned_bam(realigned_input)

    realigned_bam.out.bams
    .collect()
    .set { meth_te_bams }

    realigned_bam.out.bais
    .collect()
    .set { meth_te_bais }

    methylartist_te(meth_te_bams,meth_te_bais,te_bed.out.output,consensus.out.output)

    generate_report(analysis_preparatory.out.allIns,
    analysis_preparatory.out.insertionsTable,
    analysis_preparatory.out.annotatedInsertionsMin3,
    analysis_preparatory.out.meDeletionsMin3,
    analysis_enrichment.out.egoMF,
    analysis_enrichment.out.egoBP,
    analysis_enrichment.out.egoCC,
    analysis_enrichment.out.dio,
    analysis_enrichment.out.ncg,
    methylartist_range.out.output,
    methylartist_te.out.output,
    )

}

