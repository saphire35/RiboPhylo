process ProteomeCheck {
    input:
        path genomes
        path list
        path proteome

    output:
        path 'proteome_results', emit: proteomes

    script:
        if (list != null) {
            """
            mkdir -p proteome_results
                while read gca; do
                    if ls ${proteome}/*\${gca}* 1> /dev/null 2>&1; then
                        echo "\$gca : already present" >> proteome_check.txt
                        cp ${proteome}/*\${gca}* proteome_results/
                    else
                        if [ "${params.kingdom}" = "Eukaryota" ]; then
                            printf '[ERROR] No proteome found for assembly %s in %s. Provide a protein FASTA (.faa) for this eukaryotic assembly, bc prodigal only installed.\\n' \
                                "\$gca" "${proteome}" >&2
                            exit 1
                        fi
                        genome_file=\$(ls ${genomes}/*\${gca}* 2>/dev/null | head -n 1)
                        if [ -n "\$genome_file" ]; then
                            echo "\$gca : absent, Prodigal running" >> proteome_check.txt
                            prodigal -i "\$genome_file"  -a "proteome_results/GCA_\${gca}_protein.faa"
                        else
                            echo "\$gca not found" >> proteome_check.txt
                        fi
                fi
            done < ${list}
            """
        }
        else{
            exit 1, "Missing mandatory --list argument."
        }

}