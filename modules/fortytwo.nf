//TODO: ribodb from user is moved instead of copied, if work fails, directory empty
process RiboDBFortytwo {
    input:
        path FastaFiles
        path ribodir
        val taxdir
        path queries
    
    output:
        path '*enrich.fasta', emit: enrich_files

   
    script:
        path_ref = params.kingdom == 'Bacteria' ? '42-ribo-msas/ref_orgs/prokaryotes/*.fasta'
                                                : '42-ribo-msas/ref_orgs/eukaryotes/*.faa'
        path_idm = params.kingdom == 'Bacteria' ? '42-ribo-msas/ref_orgs/prokaryotes/mapper-prokaryotes.idm'
                                                : '42-ribo-msas/ref_orgs/eukaryotes/mapper-eukaryotes.idm'
        suffix = params.kingdom == 'Bacteria' ? '.fasta' : '.faa'
        """ 
        #Reference organisms
        mkdir ref-bank && cd ref-bank/
        git clone https://bitbucket.org/phylogeno/42-ribo-msas/
        mv ${path_ref} ./
        for REFORG in *${suffix}; do makeblastdb -in \$REFORG -dbtype prot -out `basename \$REFORG ${suffix}` -parse_seqids; done
        mv ${path_idm} ./ref-mapper.idm
        cd ..
        ##queries problem sort, 50 first why?

#if check .faa and .fasta, why only .faa here?
        #Candidate organisms
        mkdir candidate_orgs && cp $FastaFiles/*.faa candidate_orgs
        cd candidate_orgs/
        for ORG in *.faa; do makeblastdb -in \$ORG -dbtype prot -out `basename \$ORG .faa` -parse_seqids; done
        ls *.faa | perl -nle 'm/(GC[AF]_\\d{9}\\.\\d+)/ ; print join "\t", \$1, \$_' > gca_file.idm
#! to the variable...
        fetch-tax.pl gca_file.idm --taxdir=$taxdir --col=1 --sep='\t' --item-type=taxid --org-mapper
        paste gca_file.org-idm gca_file.idm | cut -f1,4 | sed 's/.faa//' > bank-mapper.idm
        #ls *.faa | sed 's/.faa//' | perl -nle 'm/(GC[AF]_\\d{9}\\.\\d+)/ ; print join "\t", \$1, \$_' > bank-mapper.idm
        cd ..
        #Part for alignements
   mkdir ribodir
        cp ${ribodir}/*.fasta ribodir/


        #YAML generator
        yaml-generator-42.pl --run_mode=phylogenomic --out_suffix=-ORPER --queries queries_test.idl --evalue=1e-05 --homologues_seg=yes \
        --max_target_seqs=1000 --templates_seg=no --bank_dir candidate_orgs --bank_suffix=.psq --bank_mapper candidate_orgs/bank-mapper.idm --ref_brh=on \
        --ref_bank_dir ref-bank --ref_bank_suffix=.psq --ref_bank_mapper ref-bank/ref-mapper.idm --ref_org_mul=0.15 --ref_score_mul=0.99 \
        --trim_homologues=off --ali_keep_lengthened_seqs=keep --aligner_mode=off --tax_reports=off --tax_dir ${taxdir} \
        --megan_like --tol_check=off

        #Run forty-two
        forty-two.pl ribodir/*.fasta --config=config-ORPER.yaml --verbosity=1 --threads=$params.cpu

        #extract new sequences from enriched ribodb
        cd ribodir/
        fasta2ali.pl *-ORPER.fasta
        grep -c "#NEW" *ORPER.fasta > count-enrich.list
        /opt/ORPER/ORPER-companion.py count-enrich.list --mode=forty
        for f in `cat enrich.list`; do grep -A1 "#NEW#" \$f.ali > \$f-enrich.ali; done
        ali2fasta.pl --degap --noguessing *enrich.ali
        mv *enrich.fasta ../
        cd ..
        """
}
