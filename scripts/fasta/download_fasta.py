from pathlib import Path
from Bio import Entrez, SeqIO
from tqdm import tqdm
import pandas as pd
import time

base_dir = Path("/home/mi/ponzej97/master_thesis_pandemic_influenza")
meta_path = base_dir / "data/metadata/ainfluenza_metadata_clean.csv"

if not meta_path.exists():
    raise FileNotFoundError(f"metadata file missing: {meta_path}")

df = pd.read_csv(meta_path)
print(df.head())

ncbi_ids = list(df[df['accession'].notna()]['accession'])
print('number of genbank accessions (ncbi):', len(ncbi_ids))

# before deduplication

print(df['host_group'].value_counts())

hosts = ['human', 'avian', 'swine']

segment_host_stats = df.groupby(['segment', 'host_group']).agg(count=('accession', 'size'), avg_length=('length', 'mean')).reset_index()
segment_host_counts = segment_host_stats.pivot(index='segment', columns='host_group', values='count').fillna(0).astype(int)
segment_host_lengths = segment_host_stats.pivot(index='segment', columns='host_group', values='avg_length').round(1)

print("Counts:\n", segment_host_counts)
print("\nAverage Lengths:\n", segment_host_lengths)

# download data from ncbi database
Entrez.email = 'janine.ponzer@fu-berlin.de'

batch_size = 100
retry = 2

fasta_out_dir = base_dir / "data/fasta/raw"
fasta_out_dir.mkdir(parents=True, exist_ok=True)

# missing_log_path = base_dir / "data/metadata/clean/missing_ids.log"
# missing_log_path.parent.mkdir(parents=True, exist_ok=True)

# check how long it takes
start_time = time.perf_counter()

for host in hosts[::-1]:            # in loop list reversed for faster curation of smaller fasta files
    for segment in range(1,9):
        
        output_fasta = fasta_out_dir / f"{host}_segment{segment}_raw.fasta"
        temp_fasta = fasta_out_dir / f"{host}_segment{segment}_raw.tmp"
        done_flag = output_fasta.parent / (output_fasta.name + ".done")

        if done_flag.exists():
            print(f"{output_fasta} already completed")
            continue

        records = df[(df["host_group"] == host) & (df["segment"] == segment)]
        ids = list(records['accession'].dropna().astype(str))
        num_ids = len(ids)

        if output_fasta.exists():
            output_fasta.unlink()

        if temp_fasta.exists():
            temp_fasta.unlink()

        counter = 0
        failed_batches = []
        description = f'downloading {host} segment {segment}'
        
        with temp_fasta.open("w") as out_handle:
            for i in tqdm(range(0, len(ids), batch_size), desc=description):
                batch_ids = ids[i:i + batch_size]
                ids_str = ",".join(batch_ids)

                fasta_batches = None

                for attempt in range(retry + 1):
                    try:
                        with Entrez.efetch(
                            db="nucleotide",
                            id=ids_str,
                            rettype="fasta",
                            retmode="text"
                        ) as handle:
                            batch_records = list(SeqIO.parse(handle, "fasta"))

                        fasta_batches = batch_records
                        break

                    except Exception as e:
                        print(
                            f"error loading batch {batch_ids[:5]}... "
                            f"attempt {attempt + 1}/{retry + 1}: {e}"
                        )
                        time.sleep(2 * (attempt + 1))

                if fasta_batches is None:
                    failed_batches.append((host, segment, i, batch_ids))
                    print(
                        f"warning: batch failed after retries "
                        f"(host={host}, segment={segment}, batch_start={i})"
                    )
                    continue

                # fetched_ids = [rec.id.split(".")[0] for rec in fasta_batches]
                # missing_ids = set(batch_ids) - set(fetched_ids)

                # if missing_ids:
                #     print(f"Missing or invalid IDs in batch {i // batch_size + 1}: {missing_ids}")
                #     with missing_log_path.open("a") as log:
                #         for mid in sorted(missing_ids):
                #             log.write(f"{host}\tsegment{segment}\t{mid}\n")

                SeqIO.write(fasta_batches, out_handle, "fasta")
                counter += len(fasta_batches)

        if counter == num_ids and not failed_batches:
            temp_fasta.replace(output_fasta)
            done_flag.touch()
        else:
            print(f"warning: file incomplete for {host} segment {segment}")
            print(f"{counter}/{num_ids} sequences downloaded")
            # temp file absichtlich behalten, damit du prüfen kannst

        print(f"{counter}/{num_ids} sequences in '{output_fasta}'")

end_time = time.perf_counter()

time_diff = end_time - start_time
print(f'download time: {time_diff:.2f} seconds')



# to be tested
results = []

for host in hosts:
    for segment in range(1, 9):
        fasta = fasta_out_dir / f"{host}_segment{segment}_raw.fasta"

        try:
            seq_count = sum(1 for _ in SeqIO.parse(str(fasta), 'fasta'))
        except FileNotFoundError:
            seq_count = None
        expected = segment_host_counts.loc[segment, host] if host in segment_host_counts.columns else None
        results.append({'segment': segment, 'host': host, 'found': seq_count, 'expected': expected})

df_check = pd.DataFrame(results)
df_check['matches'] = df_check['found'] == df_check['expected']

print(df_check)

# if successful, delete marker files with .done-flag
if df_check["matches"].all():
    for done_file in fasta_out_dir.glob("*.done"):
        done_file.unlink()

# how many nucleotides?

# folder = "downloads"
# total_bases = 0

# for root, _, files in os.walk(folder):
#     for file in files:
#         if file.endswith(".fasta") or file.endswith(".fa"):
#             filepath = os.path.join(root, file)
#             for record in SeqIO.parse(filepath, "fasta"):
#                 total_bases += len(record.seq)

# print(f"Gesamtanzahl Nukleotide: {total_bases:,}")
# print(f"Entspricht ca. {total_bases / 1e9:.2f} Gb")