from pathlib import Path
from ete3 import Tree
from ete3.treeview import NodeStyle
from collections import Counter, defaultdict
import pandas as pd


base_dir = Path("/home/mi/ponzej97/master_thesis_pandemic_influenza")
meta_dir = base_dir / "data/metadata"
tree_dir = base_dir / "results/fasttree"

meta_df = pd.read_csv(meta_dir / "ainfluenza_metadata_clean.csv")
accession_to_strain = dict(zip(meta_df["accession"], meta_df["strain"]))

for segment in range(1, 9):

    tree_path = tree_dir / f"fasttree_segment{segment}.fasttree.nwk"
    print("Processing:", tree_path)

    t = Tree(str(tree_path), format=0)
    t.set_outgroup(t.get_midpoint_outgroup()) # fasttree unrooted, need root for ancestor search, use midpoint rooting as a simple heuristic

    def parse_leaf(leaf_name):
        accession, host, segment = leaf_name.split("|")
        return accession, host, segment[-1]


    root = t
    support_threshold = 0.9
    majority_threshold = 0.7

    # first search for nearest supported ancestors (support >= threshold)
    def next_supported_ancestor(node, root, threshold):
        parent = node.up
        while parent is not None and parent is not root:
            if parent.support >= threshold:
                return parent
            parent = parent.up
        return root

    leaf_to_nsa_dict = {leaf: next_supported_ancestor(leaf, root, support_threshold) for leaf in t.get_leaves()}

    # build clusters from dictionary (NSA node ID -> list of leaves) (all leaves with the same NSA build a cluster)
    clusters = defaultdict(list)
    for leaf, node in leaf_to_nsa_dict.items():
        clusters[node].append(leaf)


    sequence_info = []
    cluster_info = []

    # for cluster_index, (node, leaves) in enumerate(clusters.items(), start=1):
    not_found = 0

    for node, leaves in clusters.items():

        # get cluster information
        cluster_hosts = [parse_leaf(leaf.name)[1] for leaf in leaves]
        cluster_size = len(leaves)
        # host_set = set(cluster_hosts)

        host_counts = Counter(cluster_hosts)  
        n_hosts = len(host_counts)
        hosts_str = ",".join(sorted(host_counts))    

        host_fracs = {h: c / cluster_size for h, c in host_counts.items()}  # ratios
        
        cluster_info.append({
            "cluster_id": id(node),
            "cluster_size": cluster_size,
            "n_hosts": n_hosts,
            "hosts": hosts_str,
            "host_counts": dict(host_counts),
            "host_fracs": host_fracs,
        })

        cluster_is_pure = (n_hosts == 1)
        is_multi = (not cluster_is_pure)

        majority_host = host_counts.most_common(1)[0][0] # richtig?
        majority_frac = host_fracs[majority_host]
        minority_hosts = set(host_counts.keys()) - {majority_host}

        # get sequence information
        for leaf in leaves:

            accession, seq_host, segment = parse_leaf(leaf.name)
            multi_host_dict = {'avian': False, 'human': False, 'swine': False} 
            is_multi = False

            # case 1: cluster includes only one host (also includes all 1-leaf clusters)

            if cluster_is_pure:

                is_multi = False
                multi_host_dict[majority_host] = True

            # case 2: cluster includes multiple hosts but only two leaves

            elif cluster_size == 2: # and (not cluster_is_pure) 

                is_multi = True
                multi_host_dict.update({h: True for h in host_counts})

            # case 3: cluster includes multiple hosts and more than 2 leaves, and host is in minority

            elif seq_host in minority_hosts: # should work for two- and three-host clusters # to-do

                is_multi = True
                multi_host_dict.update({h: True for h in host_counts})

            # case 4: cluster includes multiple hosts and more than 2 leaves, and host is majority

            else: # seq_host == majority_host

                # case 4.1: if host majority is below threshold, all sequences are multi-host
                if majority_frac < majority_threshold: # e.g. if 12:19 / 0.39:0.61 -> below threshold both sequences multi-host

                    is_multi = True
                    multi_host_dict.update({h: True for h in host_counts})

                # case 4.2: host majority is above threshold, only sequences with minority host are multi-host
                else:

                    is_multi = False
                    multi_host_dict.update({h: True for h in minority_hosts})


            # find associated strain
            strain = accession_to_strain.get(accession)

            if strain is None:
                not_found += 1

            sequence_info.append({
                "sequence_id": leaf.name,
                "accession": accession,
                "original_host": seq_host,
                "segment": segment,
                "is_multi_host": is_multi,
                "avian": multi_host_dict["avian"],
                "human": multi_host_dict["human"],
                "swine": multi_host_dict["swine"],
                "strain": strain
            })

    print("not found accesions:", not_found)

    n_leaves = len(t.get_leaves())

    seq_df = pd.DataFrame(sequence_info)

    out_dir = tree_dir / "sequence_labels"
    out_dir.mkdir(parents=True, exist_ok=True)

    outfile = out_dir / f"segment{segment}_sequence_labels_thresh{support_threshold}_maj{majority_threshold}.csv"
    seq_df.to_csv(outfile, index=False)

    print("Saved sequence table to:")
    print(outfile)

    print(f"Leaves in tree: {n_leaves}")
    print(f"Rows in seq_df: {len(seq_df)}")

    print(seq_df["is_multi_host"].value_counts())


    cluster_df = pd.DataFrame(cluster_info).sort_values(by="cluster_size", ascending=False)
    n_clusters = len(clusters)
    n_pure_clusters = (cluster_df["n_hosts"] == 1).sum()


    n_seqs_in_pure_clusters = cluster_df.loc[cluster_df["n_hosts"] == 1, "cluster_size"].sum()

    print(f"\nCLUSTER REPORT for segment {segment}\n--------")

    print("Number of NSA clusters:", n_clusters)

    print(f"- Pure clusters: {n_pure_clusters}")
    print(f"- Mixed clusters: {n_clusters - n_pure_clusters}")

    print(f"Number of sequences in tree: {n_leaves}")
    print(f"- Sequences in pure clusters: {n_seqs_in_pure_clusters}")
    print(f"- Sequences in mixed clusters: {n_leaves-n_seqs_in_pure_clusters}") # print('test', cluster_df.loc[cluster_df["n_hosts"] > 1, "cluster_size"].sum())

    print("Largest cluster:", cluster_df["cluster_size"].max())


    print("Glimpse at clusters with more than 1 host")
    multi_host_clusters_df = cluster_df[cluster_df["n_hosts"] > 1]
    print('Size:', len(multi_host_clusters_df))
    print(multi_host_clusters_df.head(30))

    out_dir = tree_dir / "clusters"
    out_dir.mkdir(parents=True, exist_ok=True)

    cluster_df.to_csv(out_dir / f"segment{segment}_cluster_summary_thresh{str(support_threshold)}.csv", index=False)

    print("3 host candidates:")
    three_host_clusters_df = cluster_df[cluster_df["n_hosts"] == 3]
    print('Size:', len(three_host_clusters_df))
    print(three_host_clusters_df.head(30))


    # three host cluster visualisieren

    host_colors = {
        "human": "blue",
        "avian": "green",
        "swine": "orange"
    }

    for cluster_id in three_host_clusters_df["cluster_id"]:
        
        for node in clusters:
            if id(node) == cluster_id:
                target_node = node
                break

        for leaf in target_node.get_leaves():
            _, host, _ = parse_leaf(leaf.name)
            
            style = NodeStyle()
            style["fgcolor"] = host_colors.get(host, "black")
            style["size"] = 6
            
            leaf.set_style(style)

        outfile = out_dir / f"segment{segment}_cluster_{cluster_id}_thresh{str(support_threshold)}.png"
        target_node.render(str(outfile), w=800)






# print("Clusters with size==2 :", (cluster_df["cluster_size"] == 2).sum()) # need to change: clusters with 2 sequences and 2 hosts
# print("Mixed clusters with majority_frac < 0.6:", (cluster_df["majority_frac"] < 0.6).sum())

# result_df = pd.DataFrame(sequence_info, columns=["sequence_id", "accession", "is_multi_host", "hosts"])
# # print(result_df)
# print(result_df[result_df["is_multi_host"]])
# print("rows:", len(result_df))

# ########
# print("\nhow big are clusters / how do clusters look like?")

# sizes = [len(v) for v in clusters.values()]
# size_counts = Counter(sizes)

# for size in sorted(size_counts):
#     print(f"{size} tips: {size_counts[size]} clusters")

# plt.bar(size_counts.keys(), size_counts.values())
# plt.yscale("log")  # optional bei starken Unterschieden
# plt.xlabel("Cluster size (number of tips)")
# plt.ylabel("Number of clusters")
# plt.show()

# plt.scatter(size_counts.keys(), size_counts.values())
# plt.yscale("log")
# plt.xlabel("Cluster size")
# plt.ylabel("Number of clusters")
# plt.show()

# singletons = size_counts.get(1, 0)
# print("Singleton clusters:", singletons)

# print("Fraction singleton clusters:",
#     singletons / len(clusters))

# print("Largest cluster size:", max(sizes))

# largest = sorted(clusters.values(), key=len, reverse=True)[:5]
# print([len(c) for c in largest])

# # how many leaves have the root as NSA (fallback)?
# root_hits = sum(1 for leaf, node in leaf_to_nsa_dict.items() if node is t)
# print("Blätter mit Fallback root:", root_hits, "von", len(leaf_to_nsa_dict))

# sizes = [len(v) for v in clusters.values()]
# cnt = Counter(sizes)

# print("Cluster count:", len(sizes))
# print("Mean size:", sum(sizes)/len(sizes))
# print("Median size:", sorted(sizes)[len(sizes)//2])

# # Wie viele Singles/Doubles/Triples?
# for s in [1, 2, 3, 4, 5, 10, 20, 50, 100]:
#     print(f"size=={s}: {cnt.get(s,0)}")

# # Anteil <=3
# small = sum(c for size, c in cnt.items() if size <= 3)
# print("Clusters size<=3:", small, f"({small/len(sizes):.2%})")

# # sizes = [len(v) for v in clusters.values()]
# # plt.hist(sizes, bins=50)
# # plt.yscale("log")
# # plt.xlabel("Cluster size")
# # plt.ylabel("Frequency")
# # plt.show()


