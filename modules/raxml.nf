process RaxmlReferenceTree {
    input:
        file ConcatFastaFile

    output:
        path 'reference.tre', emit: Tree
        path 'GC.list', emit: IdList

    script:
        """
        #transform matrix into phylip file  map-ids
        ali2phylip.pl data-ass.ali --map-ids
        #compute tree
        # -x -f a -N 100 will do a 100x rapid bootstrap analysis
        raxmlHPC-PTHREADS-AVX -T ${params.cpu} -s data-ass.phy -n data-ass-RAXML-PROTGAMMALGF-100xRAPIDBP -m PROTGAMMALGF -N 100 -f a -x 1975021703574 -p 1975021703574
        cp data-ass.idm RAxML_bipartitions.idm
        sed -i -e 's/-abbr//g' RAxML_bipartitions.idm
        cut -f1 -d"@" RAxML_bipartitions.idm > f1
        cut -f2 RAxML_bipartitions.idm > f2
        paste f1 f2 > RAxML_bipartitions.idm
        format-tree.pl RAxML_bipartitions.data-ass-RAXML-PROTGAMMALGF-100xRAPIDBP --map-ids
        mv RAxML_bipartitions.tre reference.tre
        tree2list.pl reference.tre
        grep -v "#" reference.idl > GC.list
        """
}