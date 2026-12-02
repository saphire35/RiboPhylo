
directory = file("$workflow.projectDir/taxdump")

process SetupTaxonomy {
    input:
        val taxdump
    
    output:
        val taxdir

    script:

        // set up taxdir variable
        taxdir = 'na'

        // if ribodb parameter is not specify..
        if (params.taxdump == 'local'){
            println "[ORPER-INFO] Taxdump not specified: searching in current directory"

            // check if 'taxdump' exist
            // ... if not, it create it
            if( !directory.exists() ) {
                println "[ORPER-INFO] Taxdump not found in project: creating taxdump in current directory"

                // exit process if cannot create directory
                if( !directory.mkdirs() )    {
                    exit 1, "[ORPER-WARN] Cannot create taxdump directory"
                }

                taxdir = directory

                """
                setup-taxdir.pl --taxdir=$directory
                echo $directory > taxdump_path.txt
                """
            }

            else {
                println "[ORPER-INFO] Taxdump available in current directory: using taxdump"

                taxdir = directory 

                """
                echo $directory > taxdump_path.txt
                """           

            }
        }

        else {
            println "[ORPER-INFO] Taxdump specified: using $params.taxdump"

            taxdir = taxdump

            """
            echo $taxdump > taxdump_path.txt
            """
        }
}