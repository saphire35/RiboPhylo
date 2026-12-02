#!/usr/bin/env nextflow
nextflow.enable.dsl=2

//mandatory arguments
params.kingdom == null
if (params.kingdom == null) {
    exit 1, "Missing mandatory --kingdom argument."
}


params.genome_path == null
if (params.genome_path == null) {
    exit 1, "Missing mandatory --genome_path argument."
}
params.proteome_path='none'
params.list=null
if (params.list == null) {
    exit 1, "Missing mandatory --list argument."
}


params.ribodb  = 'local'
params.taxdump = 'local'
params.cpu = 1
params.outdir = "$workflow.projectDir/ribo-results"
params.queries=null
params.version='1.0.0'





def helpMessage() {
    log.info(
        """

    Description:
        Infer a phylogenetic tree from ribosomal protein markers.
        RiboPhylo selects proteomes using an assembly accession list and uses
        Prodigal to predict missing proteomes from the corresponding assemblies.
        FortyTwo searches the candidate proteomes for marker homologs. MAFFT
        aligns the recovered markers, BMGE filters the alignments, and SCaFoS
        concatenates them into a matrix for RAxML tree inference.

    Version: ${params.version}

    Usage
        nextflow run main.nf --help

        nextflow run main.nf --kingdom Bacteria --genome_path infiles --proteome_path processed_proteome --list corelist --queries queries_test.idl --cpu 20

    Required arguments
        --kingdom         Reference dataset to use: Bacteria or Eukaryota.
        --genome_path     Directory containing genome assemblies in FASTA format.
                          Used when a matching proteome is missing.
        --proteome_path   Directory containing existing protein FASTA files (.faa). 
                          If a genome has no proteome, Prodigal will be used to predict it, so be careful that you 
                          have your proteome files if eukaryotic.
        --list            Path to the file representing input filenames 
                          (you can use the generate-corelist.sh scriptto do generate it automatically:
                          ./generate_corelist.sh genomes/).
                          Each line contains an assembly accession without its GCA_ or GCF_
                          prefix, but with its version number (e.g.: 000196515.1).
                          The pipeline uses these IDs to find the corresponding genome or proteome files by filename.
        --queries         FortyTwo query list (.idl).

    Optional arguments
        --ribodb          Path to a directory of ribosomal marker FASTA files.
                          Default: use or initialize ribodb/ in the project directory.
        --taxdump         Path to a preconfigured taxonomy directory.
                          Default: none, so initialize automatically taxdump/ in the project directory.
        --cpu             Number of threads passed to FortyTwo. Default: 1.
        --outdir          Configured output path. Default: ribo-results/
        --help            Show this help and exit.



    """.stripIndent()
    )
}

include { ProteomeCheck } from './modules/proteome.nf'
include { RiboDBSetUp } from './modules/ribodb.nf'
include { SetupTaxonomy } from './modules/taxo.nf'
include { RiboDBFortytwo } from './modules/fortytwo.nf'
include { Mafft } from './modules/mafft.nf'
include { Scafos } from './modules/scafos.nf'
include { RaxmlReferenceTree } from './modules/raxml.nf'

workflow {

      log.info("Job started at: ${new Date()}")
    log.info(
        """\
=============================================================================
R I B O   P H Y L O   (${params.version})
=============================================================================
genome_path:    ${params.genome_path}
proteome_path:  ${params.proteome_path}
list:           ${params.list}
kingdom:        ${params.kingdom} [Bacteria | Eukaryota]

ribodb:         ${params.ribodb}
taxdump:        ${params.taxdump}
outdir:         ${params.outdir}

"""
    )



    genomes_ch = Channel.fromPath(params.genome_path)
    queries_ch = Channel.fromPath(params.queries)
    list_ch = Channel.fromPath(params.list)
    proteome_ch = Channel.fromPath(params.proteome_path)

    if (params.kingdom == 'Eukaryota' || params.kingdom == 'Bacteria') {
        println "[RiboPhylo-INFO]: Using Bacteria reference dataset."
    }
    proteome_results = ProteomeCheck(genomes_ch, list_ch, proteome_ch)
    RiboDBSetUp(params.ribodb)
    SetupTaxonomy(params.taxdump)
    
    RiboDBFortytwo(proteome_results, RiboDBSetUp.out, SetupTaxonomy.out, queries_ch)
    Mafft(RiboDBFortytwo.out.enrich_files)
    // TODO: Manage empty files in Scafos
    Scafos(Mafft.out.AlignFastaFiles)
    RaxmlReferenceTree(Scafos.out.ConcatFastaFile)  






workflow.onComplete {
        def end_time = new Date()
        def duration_ms = end_time.time - start_time.time

        //convertion h/min/s
        def duration_sec = (duration_ms / 1000) as Integer
        def hours = (duration_sec / 3600) as Integer
        def minutes = ((duration_sec % 3600) / 60) as Integer
        def seconds = duration_sec % 60

        log.info("Job finished at: ${end_time}")
        log.info("Total runtime: ${hours}h ${minutes}m ${seconds}s")
    }


}
