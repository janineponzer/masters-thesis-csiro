# masters-thesis-csiro

Create sophisticated formatting for your prose and code on GitHub with simple syntax.

## Data and preprocessing

### Download of metadata

from NCBI Virus and BVBRC on 11 February 2026

* /data/metadata/ncbi_sequences_meta_260211.csv

* /data/metadata/bvbrc_sequences_meta_260211.csv

### Cleaning of metadata

* /scripts/metadata/metadata_cleaning.py

merge ncbi and bvbrc datasets on genbank accession, using standardized column names

removed entries with missing values for strain, genotype, segment, country and collection_date

ensured dates are correct and starting on earliest on 01/01/2005

ensure we have host categories avian, human, swine

ensure segment categories are 1-8

clean strain names

keep sequences that are at least 95% complete regarding length

keep strains that have all min 4 segments including HA (4) and NA (6)

genotype clean and count at least 1000


output: /data/metadata/ainfluenza_metadata_clean.csv


### FASTA download and cleaning

* /scripts/fasta/download_fasta.py

output: /data/fasta/raw/*_raw.fasta

* /scripts/fasta/clean_fasta_headers.py

output: /data/fasta/clean/*_clean.fasta

* /scripts/fasta/deduplicate_fasta_seqs.py

output: /data/fasta/dedup/*_dedup.fasta
        /data/fasta/dedup/*_dedup_map.csv


### Methods for labeling strategy

#### Similarity search

* /scripts/similarity/mmseqs_similarity_search.sh

output: /scratch

tbc here

* -- file that leads to sequence labels

-- file that compares different parameter settings


output: 

#### Phylogenetic analysis

* /scripts/msa/create_msa_per_segment.sh

output: /data/results/msa/fasttree/msa_all_hosts_segment*.aln

* /scripts/fasttree/run_fasttree.sh

output: /results/fasttree/fasttree_segment*.fasttree.nwk

* /scripts/fasttree/search_nearest_common_ancestor.py

output: /results/fasttree/clusters/segment*_sequence_labels_thresh0.9_maj0.7.csv
        /results/fasttree/clusters/segment*_cluster_summary_thresh0.9.csv
        /results/fasttree/clusters/segment*_cluster_*_thresh0.9.png


### Multi-host labeling

* /scripts/multihost/create_multi_host_info_similarity.py

output: /results/multihost/multi_host_matrix_similarity_min0.9_cov0.9.csv

* /scripts/multihost/create_multi_host_info_phylogeny.py

output: /results/multihost/multi_host_matrix_fasttree.csv


* /scripts/multihost/combine_multi_host_info.py

output: /results/multihost/multihost_fasta/fasta_multihost_class_*_segment*.fasta


(aufforderung in obiger datei, MSAs zu erzeugen)

* /scripts/multihost/create_multi_host_msa.sh

output: /results/multihost/multihost_msa/msa_multihost_class_*_segment*.aln


* /scripts/multihost/combine_multi_host_info.py 

split:

prepare_multihost_fastas.py

create_cba_input_from_msa.py

output: /results/multihost/cba_input/cba_input_class_avian_segment1.csv


### CBA