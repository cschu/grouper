#!/usr/bin/env nextflow

//params.input_file = "./GMGC10.emapper2.annotations.tsv.non_redundant_keggpw.gz"
params.input_file = "./GMGC10.emapper2.annotations.with_gene.txt.10k"
params.chunk_size = 10000
params.encode_chunk_size = 100000
params.unannotated_hash = "c591b65a0f4cd46d5125745a40c8c056"
//params.input_fasta = "/scratch/schudoma/databases/gmgc_shrink/newref_auto/../newref/GMGC10.human.95nr.linear"
params.input_fasta = "/scratch/schudoma/databases/gmgc/GMGC10.human.95nr/GMGC10.human.95nr.fna.gz"
params.index_prefix = "GMGC10.human.95nr.eecode"

params.db_columns = "/scratch/schudoma/databases/gmgc_shrink/newref_auto/columns.txt"
params.db_header = "/scratch/schudoma/databases/gmgc_shrink/newref_auto/header.txt"

params.emapper_columns = "1,5,7,10,11,12,13,14,15,16,17,18,19,20,21"


process linearise_fasta {

	/*
		Tabulate fasta file for easier access to the (gene) sequence ids.
		// can only do gzipped, unformatted fasta at this point
	*/

	input:
	path(fasta)

	output:
	path("${fasta}.linear"), emit: linear_fasta

	script:
	
	"""
	offset=\$(basename ${fasta} | cut -f 2 -d .)
	offset=\$((offset-1))
	offset=\$((offset*${params.encode_chunk_size}))
	zcat -f ${fasta} | awk -v offset=\$offset 'BEGIN { sid=""; seq="";seqct=0; } /^>/ { sid=substr(\$1, 2); seqct+=1; next; } { printf("%s\\t%s\\t%s\\n", sid, \$1, offset+seqct); }' | sort -k1,1 > ${fasta}.linear
	"""

}

process extract_annotations {

	/*
		Extract gene id + annotation colums from tab-separated functional annotation file (e.g. eggnog-mapper)
	*/

	input:
	path(emapper_output)
	output:
	path("emapper_annotated_genes.txt"), emit: annotations

	script:
	"""
	zcat -f ${emapper_output} | grep -v '^#' | cut -f ${params.emapper_columns} > emapper_annotated_genes.txt
	"""
}

process encode_chunk {

	/*
		Scatter step:
		on a block of a functional gene annotation table (columns are functional categories)
		- compute a hash for the annotation columns; this identifies a gene group
		- output gene,hash,annotation_columns
		- sort output by hash to group genes with identical annotation
	*/

	input:
	path(chunk)
	output:
	path("chunks/encoded/*"), emit: encoded
	
	script:
	"""
	mkdir -p chunks/encoded/ chunks/functional_groups
	
	zcat -f ${chunk} | grep -v '^#' | cut -f ${params.emapper_columns} > ${chunk}.columns.txt

	while IFS= read -r x; do
		gene=\$(printf "%s\n" "\$x" | cut -f 1)
		annotation=\$(printf "%s\n" "\$x" | cut -f 2-)
		encoded=\$(printf "%s\n" "\$annotation" | sha256sum - | awk '{print \$1}' | cut -c 1-13)
		printf "%s\t%s\t%s\n" "\$gene" "\$encoded" "\$annotation"
	done < ${chunk}.columns.txt > ${chunk}.encoded

	sort -k2,2 ${chunk}.encoded > chunks/encoded/${chunk}.encoded
	rm -fv ${chunk}.encoded
	
	"""

}

process extract_annotation_table {

	/*
		From raw ggroup table, extract unique gene groups into a table.	
	*/

	input:
	path(ggroup_table)

	output:
	path("annotation_table.txt"), emit: annotation_table

	script:
	"""
	
	cut -f 1,3- ${ggroup_table} | uniq | sort -S 4g -u > annotation_table.txt 
	"""

}

process sort_fasta_chunks {
	input:
	path(chunks)

	output:
	path("sorted_linear_fasta.txt"), emit: linear_fasta

	script:
	"""
	mkdir -p input/ output/ 
                                                                                     
	find . -maxdepth 1 -mindepth 1 -type l -name 'chunk.*' -exec ln -sf ../{} input/ \\;
                                                                   
	while [[ \$(ls input/ | wc -l) -gt 1 ]]; do
		n=-1
		p=0
		while [[ \$(ls input/ | wc -l) -ge 2 ]]; do 
			f3=""
			f4=""
			f5=""
			f6=""
			f7=""
			f8=""
			f1=input/\$(ls input/ | sed -n 1p)
			f2=input/\$(ls input/ | sed -n 2p)
			n=\$((n+1))
			echo 2 sort -S 4g -m -k1,1 \$f1 \$f2 \\> output/chunk.\$n
			sort -m -k1,1 \$f1 \$f2 > output/chunk.\$n &
                                                                                     
			if [[ \$(ls input/ | wc -l) -ge 4 ]]; then
				f3=input/\$(ls input/ | sed -n 3p)
				f4=input/\$(ls input/ | sed -n 4p)
				n=\$((n+1))
				echo 4 sort -S 4g -m -k1,1 \$f3 \$f4 \\> output/chunk.\$n
				sort -m -k1,1 \$f3 \$f4 > output/chunk.\$n &
                                                                                     
				if [[ \$(ls input/ | wc -l) -ge 6 ]]; then
					f5=input/\$(ls input/ | sed -n 5p)
					f6=input/\$(ls input/ | sed -n 6p)
					n=\$((n+1))
					echo 6 sort -S 4g -m -k1,1 \$f5 \$f6 \\> output/chunk.\$n
					sort -m -k1,1 \$f5 \$f6 > output/chunk.\$n &
                                                                                     
					if [[ \$(ls input/ | wc -l) -ge 8 ]]; then
						f7=input/\$(ls input/ | sed -n 7p)
						f8=input/\$(ls input/ | sed -n 8p)
						n=\$((n+1))
						echo 8 sort -S 4g -m -k1,1 \$f7 \$f8 \\> output/chunk.\$n
						sort -m -k1,1 \$f7 \$f8 > output/chunk.\$n &
					fi
				fi
			fi
	
			wait
                                                                                     
			rm -fv \$f1 \$f2 \$f3 \$f4 \$f5 \$f6 \$f7 \$f8 
		done
		if [[ \$(ls input/ | wc -l) -ge 1 ]]; then
			n=\$((n+1))
			mv -v input/* output/chunk.\$n
		fi
		mv -v output/* input/
	done

	mv -v input/* sorted_linear_fasta.txt
	"""

	
}


process generate_tables {

	/*
		Gather step:
		collect and digest the outputs from encode_chunk
		- merge pairs of sorted annotation blocks
		- then add a unique index number (8bit hexadecimal) to each gene group
		- output raw table with all information and gene/ggroup map
		//  index=0 -> no annotation, hence the awk command to generate the index immediately increments the counter to 1 instead of checking if the hash is empty
	*/

	input:
	path(chunks)

	output:
	path("with_ggroup_ids.txt"), emit: raw_gene_group_table
	path("gene_group_map_unsorted.txt"), emit: gene_group_map_unsorted

	script:
	"""
	mkdir -p input/ output/ 

	find . -maxdepth 1 -mindepth 1 -type l -name 'chunk.*' -exec ln -sf ../{} input/ \\;
                                                                       
	while [[ \$(ls input/ | wc -l) -gt 1 ]]; do
    	n=-1
		p=0
    	while [[ \$(ls input/ | wc -l) -ge 2 ]]; do 
			f3=""
			f4=""
			f5=""
			f6=""
			f7=""
			f8=""
			f1=input/\$(ls input/ | sed -n 1p)
			f2=input/\$(ls input/ | sed -n 2p)
			n=\$((n+1))
			echo 2 sort -S 4g -m -k2,2 \$f1 \$f2 \\> output/chunk.\$n
			sort -m -k2,2 \$f1 \$f2 > output/chunk.\$n &

			if [[ \$(ls input/ | wc -l) -ge 4 ]]; then
				f3=input/\$(ls input/ | sed -n 3p)
				f4=input/\$(ls input/ | sed -n 4p)
				n=\$((n+1))
				echo 4 sort -S 4g -m -k2,2 \$f3 \$f4 \\> output/chunk.\$n
				sort -m -k2,2 \$f3 \$f4 > output/chunk.\$n &

				if [[ \$(ls input/ | wc -l) -ge 6 ]]; then
					f5=input/\$(ls input/ | sed -n 5p)
					f6=input/\$(ls input/ | sed -n 6p)
					n=\$((n+1))
					echo 6 sort -S 4g -m -k2,2 \$f5 \$f6 \\> output/chunk.\$n
					sort -m -k2,2 \$f5 \$f6 > output/chunk.\$n &

					if [[ \$(ls input/ | wc -l) -ge 8 ]]; then
						f7=input/\$(ls input/ | sed -n 7p)
						f8=input/\$(ls input/ | sed -n 8p)
						n=\$((n+1))
						echo 8 sort -S 4g -m -k2,2 \$f7 \$f8 \\> output/chunk.\$n
						sort -m -k2,2 \$f7 \$f8 > output/chunk.\$n &
					fi
				fi
			fi
		
			wait

			rm -fv \$f1 \$f2 \$f3 \$f4 \$f5 \$f6 \$f7 \$f8 
    	done
    	if [[ \$(ls input/ | wc -l) -ge 1 ]]; then
			n=\$((n+1))
			mv -v input/* output/chunk.\$n
		fi
    	mv -v output/* input/
	done

	awk -F '\\t' -v OFS='\\t' 'BEGIN { hash=""; ix=0; gix=0; } { if (hash != \$2) { ++ix; gix=0; hash=\$2; } printf("%08x.%08x\\t%s\\n", ix,gix,\$0); nlines=NR; printf("%s\\t%08x.%08x\\n", \$1,ix,gix) >> "gene_group_map_unsorted.txt"; ++gix; } END { print nlines > "with_ggroup_ids.txt.nlines"; }' input/* > with_ggroup_ids.txt
	"""

}

process sort_gene_group_map {

	/*
		The mapping between gene ids and ggroup.gene ids needs to be sorted by gene_id in
		order to allow the usage of `join` for assigning the ggroup.gene ids to their sequences.
		format: gmgc_id ggroup.gene
	*/

	input:
	path(chunks)

	output:
	path("final/*"), emit: gene_group_map

	script:
	"""
	mkdir -p input/ output/ final/

    find . -maxdepth 1 -mindepth 1 -type l -name 'chunk.*' -exec sort -k1,1 {} -o input/{} \\;

	while [[ \$(ls input/ | wc -l) -gt 1 ]]; do
		n=0
		while [[ \$(ls input/ | wc -l) -ge 2 ]]; do
			f1=\$(ls input/ | head -n 1)
			f2=\$(ls input/ | tail -n 1)

			sort -m -k1,1 <(sort -k1,1 input/\$f1) <(sort -k1,1 input/\$f2) > output/chunk.\$n
			rm -fv input/\$f1 input/\$f2
			n=\$((n+1))
		done

    	if [[ \$(ls input/ | wc -l) -ge 1 ]]; then
			sort -k1,1 input/* > output/chunk.\$n
		fi
		mv -v output/* input/ 
	done

	mv -v input/* final/gene_group_map.txt
	
	"""

} 
//for i in {0..555}; do f1=$(seq -f "x%07g.encoded.sorted" $i $i); n=$((1111-i)); f2=$(seq -f "x%07g.encoded.sorted" $n $n); o=$(seq -f "y%07g.encoded.sorted" $i $i); echo sort -m -k2,2 $f1 $f2 \> $o; sort -m -k2,2 $f1 $f2 > $o; done
//[schudoma@login2 newref_auto]$ ebatch --mem 128G -t 4-00:00:00 -J BWA_INDEX --wrap "singularity exec -B /scratch /scratch/schudoma/singularity/registry.git.embl.de-schudoma-align-docker-latest.img bwa index -p GMGC10.human.95nr.eecode joined.fasta.gz"


process generate_reference_rewrite_geneids {

	/*
		Replace the original gene ids of the input genes with their encoded ggroup.gene ids.
		Genes without functional annotation receive ggroup=00000000 on the fly (avoids large join).
		Caveat: The resulting reference needs to be sorted by the new ids! (happens in sort_reference)
		This process additionally generates a gene_id -> ggroup.gene id map. (this is needed to recover the gene ids for gene-level profiling)
	*/

	input:
	path(genes_fasta)
	path(gene_group_map)

	output:
	path("final/reference/reference_unsorted.txt"), emit: unsorted_reference
	path("final/reference/reference_map.txt"), emit: reference_fasta
	
	script:
	"""
	mkdir -p final/reference

	join -1 1 -2 1 -a 2 ${gene_group_map} ${genes_fasta} | awk 'BEGIN { empty=sprintf("%08x",0); empty_ix=0; } NF==2 { \$3=\$2; \$2=sprintf("%s.%08x", empty, empty_ix++); } { printf("%s\\t%s\\n", \$2, \$3); printf("%s\\t%s\\n", \$1, \$2) >> "final/reference/reference_map.txt";}' > final/reference/reference_unsorted.txt
	"""

}

process generate_reference {
	input:
	path(genes_fasta)
	path(gene_group_map)

	output:
	path("final/reference/reference_unsorted.txt"), emit: unsorted_reference
	path("final/reference/reference_map.txt"), emit: reference_fasta

	script:
	"""
	mkdir -p final/reference

	join -1 1 -2 1 -a 2 ${gene_group_map} ${genes_fasta} | awk 'BEGIN { empty=sprintf("%08x", 0); } NF==4 { split(\$2, arr, "."); \$2=sprintf("%s.%s", \$1, arr[1]); } NF==3 { \$4=\$3; \$3=\$2; \$2=sprintf("%s.%s", \$1, empty); } { printf("%s\\t%s\\t%s\\n", \$2, \$3, \$4); printf("%s\\t%s\\n", \$1, \$2) >> "final/reference/reference_map.txt";}' > final/reference/reference_unsorted.txt
	"""
}

process dump_reference {
	input:
	path(unsorted_reference)

	output:
	path("final/reference/reference.fasta"), emit: reference_fasta

	script:
	"""
	mkdir -p final/reference/
	awk '{ printf(">%s\\n%s\\n", \$1, \$2); }' ${unsorted_reference} > final/reference/reference.fasta
	"""
	
}


process sort_reference {

	/*
		At this point, the reference is sorted by the original gene id.
		Sort reference chunks by encoded ggroup.gene id and consolidate.
		Returns a fasta file.
	*/

	input:
	path(chunks)

	output:
	path("final/reference/reference.fasta"), emit: reference_fasta

	script:
	"""
	
	mkdir -p input/ output/ final/reference/

    find . -maxdepth 1 -mindepth 1 -type l -name 'chunk.*' -exec sort -k3,3g -o input/{} {} \\;

    while [[ \$(ls input/ | wc -l) -gt 1 ]]; do
        n=-1
        p=0
        while [[ \$(ls input/ | wc -l) -ge 2 ]]; do
            f3=""
            f4=""
            f5=""
            f6=""
            f7=""
            f8=""
            f1=input/\$(ls input/ | sed -n 1p)
            f2=input/\$(ls input/ | sed -n 2p)
            n=\$((n+1))
            echo 2 sort -S 4g -m -k1,1 \$f1 \$f2 \\> output/chunk.\$n
            sort -S 4g -m -k3,3g \$f1 \$f2 > output/chunk.\$n

            if [[ \$(ls input/ | wc -l) -ge 4 ]]; then
                f3=input/\$(ls input/ | sed -n 3p)
                f4=input/\$(ls input/ | sed -n 4p)
                n=\$((n+1))
                echo 4 sort -S 4g -m -k1,1 \$f3 \$f4 \\> output/chunk.\$n
            	sort -S 4g -m -k3,3g \$f3 \$f4 > output/chunk.\$n

                if [[ \$(ls input/ | wc -l) -ge 6 ]]; then
                    f5=input/\$(ls input/ | sed -n 5p)
                    f6=input/\$(ls input/ | sed -n 6p)
                    n=\$((n+1))
                    echo 6 sort -S 4g -m -k1,1 \$f5 \$f6 \\> output/chunk.\$n
            		sort -S 4g -m -k3,3g \$f5 \$f6 > output/chunk.\$n

                    if [[ \$(ls input/ | wc -l) -ge 8 ]]; then
                        f7=input/\$(ls input/ | sed -n 7p)
                        f8=input/\$(ls input/ | sed -n 8p)
                        n=\$((n+1))
                        echo 8 sort -S 4g -m -k1,1 \$f7 \$f8 \\> output/chunk.\$n
            			sort -S 4g -m -k3,3g \$f7 \$f8 > output/chunk.\$n
                    fi
                fi
            fi

            wait

            rm -fv \$f1 \$f2 \$f3 \$f4 \$f5 \$f6 \$f7 \$f8
        done
        if [[ \$(ls input/ | wc -l) -ge 1 ]]; then
            n=\$((n+1))
			mv -v input/* output/chunk.\$n
        fi
        mv -v output/* input/
    done

	awk '{ printf(">%s\\n%s\\n", \$1, \$2); }' input/* > final/reference/reference.fasta
	"""
}

process build_minimap2_index {

	input:
	path(fasta)

	output:
	path("final/index/*.mmi"), emit: index

	script:
	"""
	mkdir -p final/index/
	minimap2 -x sr -d final/index/${params.index_prefix}.mmi ${fasta}
	"""


}


process build_bwa_index {

	/*
		Build a bwa index from the reference sequences.
	*/

	input:
	path(fasta)

	output:
	path("final/index/*"), emit: bwa_index

	script:
	"""
	mkdir -p final/index/
	bwa index -b 100000000 -p final/index/${params.index_prefix} ${fasta}
	touch final/index/${params.index_prefix}
	"""
	
}

process build_annotation_db {

	/*
		Build an sqlite database containing encoded functional annotations of the individual gene groups using build_custom_database.
	*/

	input:
	path(annotations)
	path(columns)
	path(header)

	output:
	path("final/db/*"), emit: database

	script:
	"""
	mkdir -p final/db tmp/
	cut -f 1,3- ${annotations} | awk -v OFS='\\t' -F '\\t' '{ split(\$1, arr, "."); \$1=arr[1]; print \$0; }' | uniq | sort -T tmp/ -u > annotations_without_hash.txt
	build_custom_database --initialise_db --columns \$(cat ${columns}) --header \$(cat ${header}) final/db/${params.index_prefix}.sqlite3 annotations_without_hash.txt
	"""
}



workflow {

	in_ch = Channel.fromPath(params.input_file)

	//extract_annotations(in_ch)

	//linearise_fasta(params.input_fasta)
	fasta_ch = Channel.fromPath(params.input_fasta)
	linearise_fasta(fasta_ch.splitText(by: params.encode_chunk_size, file: "chunk"))

	sort_fasta_chunks(linearise_fasta.out.linear_fasta.collect())

	//encode_chunk(extract_annotations.out.annotations.splitText(by: params.chunk_size, file: "chunk"))
	encode_chunk(
		in_ch.splitText(by: params.encode_chunk_size, file: "chunk")
	)

	generate_tables(encode_chunk.out.encoded.collect())

	extract_annotation_table(generate_tables.out.raw_gene_group_table)

	build_annotation_db(extract_annotation_table.out.annotation_table, params.db_columns, params.db_header)

	sort_gene_group_map(
		generate_tables.out.gene_group_map_unsorted.splitText(by: params.chunk_size, file: "chunk").collect()
	)

	//generate_reference(linearise_fasta.out.linear_fasta, sort_gene_group_map.out.gene_group_map)
	generate_reference(sort_fasta_chunks.out.linear_fasta, sort_gene_group_map.out.gene_group_map)

	sort_reference(generate_reference.out.unsorted_reference.splitText(by: params.encode_chunk_size, file: "chunk").collect())
	//dump_reference(generate_reference.out.unsorted_reference)

	// build_bwa_index(sort_reference.out.reference_fasta)
	//build_bwa_index(dump_reference.out.reference_fasta)
	build_minimap2_index(sort_reference.out.reference_fasta)

}
