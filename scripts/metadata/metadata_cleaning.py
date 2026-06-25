from pathlib import Path
import numpy as np
import pandas as pd
import re

# downloaded data from 01.01.2005 to 11.02.2026

meta_dir = Path("data/metadata")

# import data and standardize column names
print('\n-------------------------------------')
print('1. READ DATA, CLEAN COLUMN NAMES, CHOOSE COLUMNS, CREATE DATAFRAMES')
print('-------------------------------------')

df_ncbi = pd.read_csv(meta_dir / "ncbi_sequences_meta_260211.csv",
                      converters={'Host': lambda x: str(x).strip().lower()})

# print(df_ncbi.head())

df_bvbrc = pd.read_csv(meta_dir / "bvbrc_sequences_meta_260211.csv",
                       converters={'Genome Status': lambda x: str(x).strip().lower(),
                                   'Host Name': lambda x: re.split(r'[;,:\d]', str(x))[0].strip().lower(), 
                                   'Host Common Name': lambda x: str(x).strip().lower(), 
                                   'Host Group': lambda x: str(x).strip().lower()})

# print(df_bvbrc.head())

# set column names in lower case and snake case
df_ncbi.columns = df_ncbi.columns.str.lower()
df_bvbrc.columns = df_bvbrc.columns.str.lower()
df_bvbrc.columns = df_bvbrc.columns.str.replace(r'\s+', '_', regex=True)

ncbi_colums = ['accession', 'organism_name', 'genotype', 'segment', 'length', 'nuc_completeness', 'country', 'host', 'collection_date']

df_ncbi = df_ncbi[ncbi_colums]
print('ncbi initial number of sequences:', len(df_ncbi))

bvbrc_columns = ['genome_id', 'genbank_accessions', 'genome_name', 'subtype', 'segment', 'size', 'genome_status', 
                 'isolation_country', 'host_name', 'host_common_name', 'host_group', 'collection_date'] 

df_bvbrc = df_bvbrc[bvbrc_columns]
print('bvbrc initial number of sequences:', len(df_bvbrc))

# rename column names for consistency and later merging
df_ncbi = df_ncbi.rename(columns={'organism_name': 'strain',
                                  'genotype': 'subtype',
                                  'nuc_completeness': 'completeness'})

df_bvbrc = df_bvbrc.rename(columns={'genome_id': 'bvbrc_id',
                                    'genbank_accessions': 'accession',
                                    'genome_name': 'strain',
                                    'size': 'length',
                                    'genome_status': 'completeness',
                                    'isolation_country': 'country',
                                    'host_name': 'host'})

print(df_ncbi.info())
print(df_bvbrc.info())

print('\nncbi shape:', df_ncbi.shape)
print('bvbrc shape:', df_bvbrc.shape)


print('\n-------------------------------------')
print('2. PREPROCESSING BEFORE MERGING')
print('-------------------------------------')

# CHECK FOR AND REMOVE DUPLICATE IDs IN METADATA

# no duplicates in NCBI data

duplication_counts = df_bvbrc['accession'].value_counts()
print('number of non-unique accessions in bvbrc metadata:', (duplication_counts > 1).sum())

df_bvbrc = df_bvbrc.drop_duplicates(subset='accession', keep='first') # tested: segment is consistent over accessions

print('\nafter dropping duplicates in df_bvbrc:', df_bvbrc['accession'].duplicated().sum())
# duplication_counts = df_bvbrc['accession'].value_counts()
# print('number of non-unique accessions in bvbrc metadata:', (duplication_counts > 1).sum())

print('new bvbrc shape:', df_bvbrc.shape)

# CHECK FOR ACCESSION DUPLICATES IN BOTH DATASETS

ncbi_ids = set(df_ncbi['accession'])
bvbrc_ids = set(df_bvbrc['accession'])

common_ids = ncbi_ids.intersection(bvbrc_ids)
print(f'\ncommon genbank accessions: {len(common_ids)}')

only_in_ncbi = ncbi_ids - bvbrc_ids
print(f'only in ncbi: {len(only_in_ncbi)}')

only_in_bvbrc = bvbrc_ids - ncbi_ids
print(f'only in bvbrc: {len(only_in_bvbrc)}')

print('note: final dataset must not include duplicates, but we can gain additional information from duplicates when merging the datasets, e.g. if one dataset has more complete metadata for a given accession than the other dataset')


print('\n-------------------------------------')
print('3. MERGING DATASETS ON ACCESSION')
print('-------------------------------------')

# print('number of unique names in ncbi:', df_ncbi["strain"].dropna().value_counts().head())
# print('number of unique names in bvbrc:', df_bvbrc["strain"].dropna().value_counts().head())
print('checked: name values (strain names) of bvbrc table are more systematic than those of ncbi table, so we will prefer bvbrc values for strain column when merging')

df_merged = pd.merge(df_ncbi, df_bvbrc, on='accession', how='outer', suffixes=('_ncbi', '_bvbrc'))
print('merged df shape', df_merged.shape)
print('accession duplicate rows after merge:', df_merged['accession'].duplicated().sum())
print(df_merged.head())

# find all column pairs with same base name but different suffixes
pairs = []
for col in df_merged.columns:
    if col.endswith('_ncbi'):
        base = col[:-5]
        other = f'{base}_bvbrc'
        if other in df_merged.columns:
            pairs.append((col, other))

# we want to prefer ncbi values if they are not NaN, except for 'strain' where we prefer bvbrc values
# combine columns in each pair, prefering ncbi values except for 'strain' (more accurate in bvbrc database)
# A.combine_first(B) means: take value from A if not NaN, otherwise take value from B
for col_ncbi, col_bvbrc in pairs:
    base = col_ncbi.replace('_ncbi', '')

    if base == 'strain':
        df_merged[base] = df_merged[col_bvbrc].combine_first(df_merged[col_ncbi])
    else:
        df_merged[base] = df_merged[col_ncbi].combine_first(df_merged[col_bvbrc])

df_merged = df_merged.drop(columns=[c for pair in pairs for c in pair])

column_order = ['accession', 'bvbrc_id', 'strain', 'subtype', 'segment', 'length', 'completeness', 
                'country', 'host', 'host_common_name', 'host_group', 'collection_date']

df_merged = df_merged[[col for col in column_order if col in df_merged.columns]]

print(df_merged.head())
print(df_merged.info())
print('after combining columns:', df_merged.shape)


print('\n-------------------------------------')
print('4. DROP ENTRIES WITH NAN VALUES FOR COLUMNS STRAIN, SUBTYPE, SEGMENT, COUNTRY AND COLLECTION_DATE')
print('-------------------------------------')

df_merged = df_merged.replace(["", " ", "nan", "NaN", "NA", "None"], np.nan)
df_merged = df_merged.dropna(subset=['strain', 'subtype', 'segment', 'country', 'collection_date'])

print(df_merged.info())
print('after dropping entries with nans:', df_merged.shape)


print('\n-------------------------------------')
print('5. CONVERT COLLECTION DATE TO DATETIME AND FILTER RANGE >= 2005-01-01')
print('-------------------------------------')

# print(df_merged['collection_date'].head(20)) # glimpse

s = df_merged["collection_date"].astype(str).str.strip()

date_ymd = s.str.match(r"^\d{4}-\d{2}-\d{2}$", na=False)
date_ym  = s.str.match(r"^\d{4}-\d{2}$", na=False)
date_y   = s.str.match(r"^\d{4}$", na=False)
date_d_mon_y = s.str.match(r"^\d{2}-[A-Za-z]{3}-\d{4}$", na=False)
date_mon_y = s.str.match(r"^[A-Za-z]{3}-\d{4}$", na=False)

parsed = pd.Series(pd.NaT, index=s.index, dtype="datetime64[ns]")

# add first day of month or year to incomplete dates and replace
parsed.loc[date_ymd] = pd.to_datetime(s.loc[date_ymd], format="%Y-%m-%d", errors="coerce")
parsed.loc[date_ym] = pd.to_datetime(s.loc[date_ym] + "-01", format="%Y-%m-%d", errors="coerce")
parsed.loc[date_y] = pd.to_datetime(s.loc[date_y] + "-01-01", format="%Y-%m-%d", errors="coerce")
parsed.loc[date_d_mon_y] = pd.to_datetime(s.loc[date_d_mon_y], format="%d-%b-%Y", errors="coerce")
parsed.loc[date_mon_y] = pd.to_datetime("01-" + s.loc[date_mon_y], format="%d-%b-%Y", errors="coerce")

df_merged["collection_date_parsed"] = parsed

print('after parsing:')
print(df_merged[["collection_date", "collection_date_parsed"]].head(20))
print("unparsed (NaT):", df_merged["collection_date_parsed"].isna().sum())

# bad_examples = df_merged.loc[df_merged["collection_date_parsed"].isna(), "collection_date"].value_counts().head(30)
# print("\nTop unparsed raw values:")
# print(bad_examples)

start_date = pd.Timestamp("2005-01-01")

print('oldest collection date:', df_merged['collection_date_parsed'].min())
print('number of entries with collection date before 2005:', (df_merged['collection_date_parsed'] < start_date).sum())

df_merged = df_merged[df_merged["collection_date_parsed"] >= start_date].copy()

print("oldest collection date:", df_merged["collection_date_parsed"].min())
print("newest collection date:", df_merged["collection_date_parsed"].max())

df_merged["collection_date"] = df_merged["collection_date_parsed"]
df_merged = df_merged.drop(columns=["collection_date_parsed"])

print(df_merged.info())
print('after dropping entries with wrong or missing date:', df_merged.shape)


print('\n-------------------------------------')
print('6. CLEAN HOST COLUMNS')
print('-------------------------------------')

hosts = df_merged["host"].dropna().unique()
print("number of unique hosts:", len(hosts)) # 703 versch. hosts

hostcns = df_merged["host_common_name"].dropna().unique()
print("number of unique host common names:", len(hostcns)) # 293 versch. host common names

hostgrps = df_merged["host_group"].dropna().unique()
print('host groups:', list(hostgrps)) # 3 host groups: avian, human, nonhuman mammal


print('\n- DROPPING ENTRIES WITH INCORRECT HOST_COMMON_NAME-HOST CONNECTION -')

print('all humans in host_common_name are also humans in host_group')
print(df_merged["host_common_name"].value_counts()['human'])
print(df_merged["host_group"].value_counts()['human'])

# which hosts are behind host_common_name 
print(df_merged.loc[df_merged['host_group'].eq('human'), 'host'].value_counts(dropna=False))

# problem: some entries with common name human have an animal name as host -> errorous entries
# drop entries with host group human but host not homo sapiens or human
df_merged = df_merged[~(df_merged["host_group"].eq("human") & (~df_merged["host"].isin(["homo sapiens", "human"])))]

# then rename all host=human to host=homo sapiens
df_merged["host"] = df_merged["host"].replace({"human": "homo sapiens"})

# are there now still entries, where host is homo sapiens, but host_common_name is wrong? delete those entries?
print(df_merged.loc[df_merged["host"].eq("homo sapiens"), "host_common_name"].value_counts(dropna=False))

df_merged = df_merged[~((df_merged["host"] == "homo sapiens") & (~df_merged["host_common_name"].isin(["human"])) & (df_merged["host_common_name"].notna()))]

# not all "nonhuman mammals" are pigs, because bvbrc dataset let me only choose filter either by host_common_name or by host_group
# we find the host swine through host_common_name == 'pig'
print(df_merged.loc[df_merged['host_common_name'].eq('pig'), 'host'].value_counts(dropna=False))

df_merged = df_merged[~(df_merged["host_common_name"].eq("pig") & df_merged["host"].isin(['anas platyrhynchos']))]

check_avian = df_merged.loc[df_merged["host_group"].eq("avian") & df_merged["host_common_name"].isin(["human", "homo sapiens", "pig", "swine"]), ["host_group", "host_common_name", "host"]]
print(check_avian) # keine probleme mit avian

print('after dropping entries with inconsistent host labels:', df_merged.shape)
print(df_merged.info())

# print(df_merged.loc[df_merged["host_group"].eq("human"), "host"].value_counts(dropna=False))
# print(df_merged.loc[df_merged["host_group"].eq("human"), "host_common_name"].value_counts(dropna=False))

# print(df_merged.loc[df_merged["host_group"].eq("swine"), "host"].value_counts(dropna=False))
# print(df_merged.loc[df_merged["host_group"].eq("swine"), "host_common_name"].value_counts(dropna=False))

# print(df_merged.loc[df_merged["host_group"].eq("avian"), "host"].value_counts(dropna=False))
# print(df_merged.loc[df_merged["host_group"].eq("avian"), "host_common_name"].value_counts(dropna=False))

# 1339090 entries
#  8   host              1339090 non-null  object
#  9   host_common_name  1323326 non-null  object
#  10  host_group        1323326 non-null  object
# alle haben host, aber nicht alle haben host_common_name und host_group


print('\n- FILL MISSING HOST_COMMON_NAME AND HOST_GROUP -')

# assign bvbrc host_common_name and host_group to ncbi hosts where missing

missing = df_merged["host_common_name"].isna() & df_merged["host_group"].isna()
print(f"entries with missing host_common_name or host_group: {missing.sum()}")

# for those ncbi entries with host = homo sapiens and no joined host_common_name/host_group from bvbrc, fill NaN values with "human"
fill_human = missing & df_merged["host"].eq("homo sapiens")

df_merged.loc[fill_human, ["host_common_name", "host_group"]] = "human"

# Build mapping: host -> (host_common_name, host_group) from rows where common_name == pig
swine_mapping = (
    df_merged.loc[df_merged["host_common_name"].eq("pig"), ["host", "host_common_name", "host_group"]]
    .dropna(subset=["host_common_name", "host_group"])
    .drop_duplicates(subset=["host"])
    .set_index("host")[["host_common_name", "host_group"]]
)

fill_swine = missing & df_merged["host"].isin(swine_mapping.index)

df_merged.loc[fill_swine, "host_common_name"] = df_merged.loc[fill_swine, "host"].map(swine_mapping["host_common_name"])
df_merged.loc[fill_swine, "host_group"] = df_merged.loc[fill_swine, "host"].map(swine_mapping["host_group"])

# Build mapping: host -> host_common_name from rows where host_group == avian
avian_mapping = (
    df_merged.loc[df_merged["host_group"].eq("avian"), ["host", "host_common_name"]]
    .dropna(subset=["host_common_name"])
    .drop_duplicates(subset=["host"])
    .set_index("host")["host_common_name"]
)

mask_avian_fill = missing & df_merged["host"].isin(avian_mapping.index)

df_merged.loc[mask_avian_fill, "host_common_name"] = df_merged.loc[mask_avian_fill, "host"].map(avian_mapping)
df_merged.loc[mask_avian_fill, "host_group"] = "avian"

print(f"after filling missing: {df_merged['host_common_name'].isna().sum()} missing host_common_name, {df_merged['host_group'].isna().sum()} missing host_group")

print('\n- KEEPING ENTRIES WITH MAIN HOSTS -')

# keep only human, avian, pig sequences (host = homo sapiens, host_common_name = pig, host_group = avian)
mask = (
    (df_merged['host'] == 'homo sapiens') |
    (df_merged['host_common_name'].isin(['pig'])) |
    (df_merged['host_group'] == 'avian')
)

df_filtered = df_merged[mask].reset_index(drop=True)

# change host_group 'non-human' mammal to 'swine'
df_filtered.loc[df_filtered["host_group"] == "nonhuman mammal", "host_group"] = "swine"

print('after filtering hosts:', df_filtered.shape)

print(f"after filtering missing: {df_filtered['host_common_name'].isna().sum()} missing host_common_name, {df_filtered['host_group'].isna().sum()} missing host_group")

print(len(df_filtered['host'].unique()))
print(len(df_filtered['host_common_name'].unique()))
print(len(df_filtered['host_group'].unique()))

print(df_filtered['host_group'].value_counts())


print('\n-------------------------------------')
print('7. CLEAN SEGMENT NAMES')
print('-------------------------------------')

print('unique values in segment column:', df_filtered['segment'].unique())
# print(len(df_filtered['segment']))

# convert to string for mapping and strip whitespace
df_filtered['segment'] = df_filtered['segment'].astype(str).str.strip()

segment_mapping = {
    'PB2': '1',
    'PB1': '2',
    'PA': '3',
    'HA': '4',
    'NP': '5',
    'NA': '6',
    'M': '7',
    'NS': '8'
}

df_filtered['segment'] = df_filtered['segment'].replace(segment_mapping)
print('protein names mapped to segment number:', df_filtered['segment'].unique())

df_filtered['segment'] = (df_filtered['segment'].str.extract(r'(\d+)').fillna(df_filtered['segment']))
print('extracted numbers from string:', df_filtered['segment'].unique())

df_filtered['segment'] = pd.to_numeric(df_filtered['segment'], errors='coerce')
print('converted to integer:', df_filtered['segment'].unique())

df_filtered = df_filtered[df_filtered['segment'].isin(range(1, 9))].reset_index(drop=True)
print(df_filtered['segment'].value_counts())

df_filtered = df_filtered.dropna(subset=['segment']).reset_index(drop=True)
print(df_filtered['segment'].unique())
print(len(df_filtered['segment']))

print('after cleaning segment numbers:', df_filtered.shape)


print('\n-------------------------------------')
print('8. CLEAN STRAIN NAMES')
print('-------------------------------------')

def clean_strain(x):
    x = str(x).strip()
    x = re.sub(r'^Influenza A virus\s*', '', x, flags=re.IGNORECASE)
    x = re.sub(r'^\(A/', 'A/', x)
    x = x.replace('))', ')')
    return x.strip()

df_filtered['strain'] = df_filtered['strain'].apply(clean_strain)

df_filtered.loc[df_filtered['strain'].str.strip() == '', 'strain'] = None
df_filtered = df_filtered.dropna(subset=["strain"]).copy()

strain_segment_counts = df_filtered.groupby('strain')['segment'].nunique()
print(strain_segment_counts)

segment_distribution = strain_segment_counts.value_counts().sort_index(ascending=False)
print("Number of strains with X unique segments:")
print(segment_distribution)

print('after cleaning strain names:', df_filtered.shape)


print('\n-------------------------------------')
print('9. CHECK COMPLETENESS RATIO OF PARTIAL SEQUENCES')
print('-------------------------------------')

avg_complete_length = df_filtered[df_filtered['completeness'] == 'complete'].groupby('segment')['length'].mean().rename('complete_length')
print("average length of complete sequences per segment:")
print(avg_complete_length)

print('filter out partial sequences under 95% of complete length')

df_ref = df_filtered.merge(avg_complete_length, left_on='segment', right_index=True, how='left')
print(df_ref.columns)

df_ref['sufficient_length'] = df_ref['length'] >= 0.95 * df_ref['complete_length']

missing_ref = df_ref['complete_length'].isna().sum()
print("rows with missing complete reference:", missing_ref)

df_filtered = df_ref[df_ref['sufficient_length']].drop(columns=['complete_length', 'sufficient_length']).reset_index(drop=True)

report = df_ref.groupby('segment').agg(n=('accession', 'count'), ge95=('sufficient_length', 'sum'))
report['percent_ge95'] = report['ge95'] / report['n'] * 100
print(report)

print('after filtering out sequences <95% completeness:', df_filtered.shape)


print('\n-------------------------------------')
print('10. REMOVE ENTRIES WITH SUBTYPE COUNT < 1000 OR SUBTYPE = MIXED / Hx')
print('-------------------------------------')

gt_count = df_filtered['subtype'].value_counts()
print(gt_count) 

filtered_subtypes = gt_count[gt_count >= 1000].index
filtered_subtypes = [g for g in filtered_subtypes if str(g).lower() != "mixed"]
df_filtered = df_filtered[df_filtered['subtype'].isin(filtered_subtypes)].copy()

pattern_complete = re.compile(r'^H\d+N\d+$', re.IGNORECASE)
df_filtered = df_filtered[df_filtered['subtype'].str.match(pattern_complete, na=False)]

print('after cleaning subtype and setting threshold of at least 1000 sequences per subtype:', df_filtered.shape)


print('\n-------------------------------------')
print('11. CHECK FOR COMPOSITION OF SEGMENTS IN STRAINS (MIN 4 SEGMENTS AND HA AND NA)')
print('-------------------------------------')

strain_segments = df_filtered.groupby('strain')['segment'].apply(list)
print(strain_segments)

has_min_segments = strain_segments.apply(lambda x: len(set(x)) >= 4)  # is 4 fine, or should we change to another number?
has_HA_NA = strain_segments.apply(lambda x: 4 in x and 6 in x)
valid_strains = has_min_segments & has_HA_NA

df_filtered = df_filtered[df_filtered['strain'].isin(valid_strains[valid_strains].index)]

print('after filtering strains with segment count < 4 or without HA & NA segments:', df_filtered.shape)

strain_segments = df_filtered.groupby('strain')['segment'].apply(list)
print(strain_segments)

segments_per_strain = df_filtered.groupby('strain')['segment'].nunique()

segment_distribution = segments_per_strain.value_counts().sort_index()

print(segment_distribution)


print('\n-------------------------------------')
print('12. SAVE CLEANED DATASET (sorted by host and segment)')
print('-------------------------------------')

# remove bvbrc_id column, because it is not unique and we cannot use it as an identifier for sequences
df_filtered = df_filtered.drop(columns='bvbrc_id')
df_filtered = df_filtered.sort_values(by=["host_group", "segment", "completeness", "strain"]).reset_index(drop=True)
print(df_filtered.info())

print("IDs are unique:", df_filtered['accession'].is_unique)

df_filtered.to_csv(meta_dir / "ainfluenza_metadata_clean.csv", index=False)

print("dataset saved!\n")


n_strains = df_filtered['strain'].nunique()
print("number of individual strains in dataset:", n_strains)

strain_segment_counts = df_filtered.groupby('strain')['segment'].nunique()

segment_distribution = strain_segment_counts.value_counts().sort_index(ascending=False)
print("number of strains with X segments:")
print(segment_distribution)

# how many subtypes have different hosts
host_counts = df_filtered.groupby('subtype')['host_group'].nunique()
multi_host_subtypes = host_counts[host_counts > 1]
print("how many subtypes")
print(multi_host_subtypes.sum())

# how many strains per subtype and host
strain_host_counts = (
    df_filtered
    .drop_duplicates(subset=['strain', 'host_group'])
    .groupby(['subtype', 'host_group'])
    .size()
    .unstack(fill_value=0)
)

strain_host_counts_multi = strain_host_counts.loc[multi_host_subtypes.index]

print(strain_host_counts_multi)