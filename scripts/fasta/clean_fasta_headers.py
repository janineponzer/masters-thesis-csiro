from pathlib import Path
import pandas as pd
from Bio import SeqIO
from tqdm import tqdm

base_dir = Path("/home/mi/ponzej97/master_thesis_pandemic_influenza")
meta_dir = base_dir / "data/metadata"
raw_fasta_dir = base_dir / "data/fasta/raw"
clean_fasta_dir = base_dir / "data/fasta/clean"

clean_fasta_dir.mkdir(parents=True, exist_ok=True)

meta_path = meta_dir / "ainfluenza_metadata_clean.csv"
meta_df = pd.read_csv(meta_path, dtype={'accession': str, 'host_group': str})

valid_ids = set(meta_df['accession'])
hosts = list(meta_df['host_group'].unique())

for host in hosts:
    for segment in range(1,9):

        original_fasta = raw_fasta_dir / f"{host}_segment{segment}_raw.fasta"
        cleaned_fasta = clean_fasta_dir / f"{host}_segment{segment}_clean.fasta"

        if not original_fasta.exists():
            print(f"fasta input file missing: {original_fasta}")
            continue

        cleaned_entry = []
        for record in tqdm(SeqIO.parse(original_fasta, "fasta"), ncols=100, 
                           desc=f"Cleaning header of {host} segment {segment}"):
            accession = record.id.split('.')[0]
            if accession in valid_ids:
                record.id = f"{accession}|{host}|segment{str(segment)}"
                record.description = ""
                cleaned_entry.append(record)
            else:
                print(f'accession {accession} not found in meta table')

        SeqIO.write(cleaned_entry, cleaned_fasta, "fasta")