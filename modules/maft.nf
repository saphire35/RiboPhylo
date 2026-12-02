process Mafft {
    input:
        file FastaFiles

    output:
        path '*-align.fasta', emit: AlignFastaFiles

    script:
        """
        #added this suppression because scafos is not happy with parenthesis
        perl -i.bak -ple 's/[()]//g' *.fasta
        
        perl -i.bak -ple 's/#NEW#//' *.fasta
        for f in `ls *.fasta | sed 's/.fasta//'`; do mafft --auto --reorder \$f.fasta > \$f-align.fasta; done
        """
}