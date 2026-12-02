# Reads 'gwas_catalog.tsv', 'uniprot_sequences.fasta', 'elm_corrected_sorted_filtered.tsv' and 'elm_interactions.tsv'
# Places genome-wide significant GWAS missense hits on UniProt residues by matching rsIDs with the EBI Proteins API
# Writes 'gwas_missense.tsv' (residue-level hits in ELM proteins)
# and 'gwas_genes.tsv' (gene-level traits of ELM proteins and their ELM binding partners)

import time
import requests
import pandas as pd
from gnomAD_api import fetch, BATCH
from disease_overlap import load_fasta

P_CUTOFF = 5e-8  # genome-wide significance


def load_gwas():
    columns = ['DISEASE/TRAIT', 'MAPPED_TRAIT', 'MAPPED_GENE', 'SNPS', 'SNP_ID_CURRENT',
               'CONTEXT', 'INTERGENIC', 'P-VALUE', 'PUBMEDID']
    gwas = pd.read_csv('gwas_catalog.tsv', sep='\t', usecols=columns, dtype=str, low_memory=False)
    gwas['pvalue'] = pd.to_numeric(gwas['P-VALUE'], errors='coerce')
    gwas = gwas[gwas['pvalue'] <= P_CUTOFF]
    # SNP_ID_CURRENT is the current rsID number; fall back to SNPS when it's a single rsID
    current = 'rs' + gwas['SNP_ID_CURRENT'].fillna('').str.strip()
    single = gwas['SNPS'].fillna('').str.strip()
    gwas['rsID'] = current.where(current.str.fullmatch(r'rs\d+'), single.where(single.str.fullmatch(r'rs\d+'), ''))
    gwas = gwas[gwas['rsID'] != '']
    # MAPPED_GENE examples: 'SH2B3, ATXN2' (in both genes), 'CFH' or 'A - B' (intergenic, nearest genes)
    gwas['genes'] = gwas['MAPPED_GENE'].fillna('').str.split(r', |; | - ')
    return gwas.rename(columns={'DISEASE/TRAIT': 'trait', 'MAPPED_TRAIT': 'mapped_trait', 'PUBMEDID': 'pubmed'})


def parse(entries):
    rows = []
    for entry in entries:
        seq = entry['sequence']
        for feature in entry['features']:
            # dbSNP, gnomAD, TOPMed etc. all list the same rsID
            rsids = {x['id'] for x in feature.get('xrefs', []) if x.get('id', '').startswith('rs')}
            pos = int(feature['begin'])
            if not rsids or pos > len(seq) or seq[pos - 1] != feature.get('wildType'):
                continue  # no rsID, or mapped from a non-canonical transcript
            rows += [(entry['accession'], pos, feature['wildType'], feature['mutatedType'], rsid) for rsid in rsids]
    return rows


def main():
    _, genes = load_fasta()
    accs = set(pd.read_csv('elm_corrected_sorted_filtered.tsv', sep='\t')['UniProtID'])
    gwas = load_gwas()
    print(f'{len(gwas)} associations with p <= {P_CUTOFF}')

    # residue-level: only query proteins whose gene carries a significant missense hit
    missense = gwas[gwas['CONTEXT'].str.contains('missense', na=False)]
    missense_genes = set(missense['genes'].explode())
    query = sorted(a for a in accs if genes.get(a) in missense_genes)
    batches = [query[i:i + BATCH] for i in range(0, len(query), BATCH)]
    print(f'{len(missense)} missense associations; {len(query)} ELM proteins to query')

    rows = []
    with requests.Session() as session:
        session.headers['Accept'] = 'application/json'
        for i, batch in enumerate(batches, 1):
            rows += parse(fetch(session, batch))
            print(f'{i}/{len(batches)} batches done')
            time.sleep(1)
    residues = pd.DataFrame(rows, columns=['UniProtID', 'position', 'wildtype', 'mutation', 'rsID']).drop_duplicates()

    # join on rsID; keep the strongest p-value per variant and trait
    hits = residues.merge(missense[['rsID', 'trait', 'mapped_trait', 'pvalue', 'pubmed']], on='rsID')
    hits = (hits.sort_values('pvalue')
                .drop_duplicates(['UniProtID', 'position', 'mutation', 'rsID', 'trait'])
                .sort_values(['UniProtID', 'position', 'mutation', 'pvalue']))
    hits.to_csv('gwas_missense.tsv', sep='\t', index=False)
    print(f'{len(hits)} variant-trait rows, {hits["rsID"].nunique()} rsIDs at '
          f'{hits[["UniProtID", "position"]].drop_duplicates().shape[0]} residues in {hits["UniProtID"].nunique()} proteins; '
          f'{missense["rsID"].nunique() - hits["rsID"].nunique()} missense rsIDs not placed (gene not an ELM protein, or not in the API)')

    # gene-level: traits of SNPs inside ELM proteins and their human ELM partners (for case studies)
    interactions = pd.read_csv('elm_interactions.tsv', sep='\t')
    human = interactions['taxonomyElm'].str.startswith('9606(') & interactions['taxonomyDomain'].str.startswith('9606(')
    partners = set(interactions.loc[human, 'interactorDomain'].str.split('-').str[0].replace({'P62158': 'P0DP23'}))  # calmodulin, see case_studies.py
    wanted = {genes[a] for a in accs | partners if genes.get(a)}
    in_gene = gwas[gwas['INTERGENIC'] == '0'].explode('genes')
    in_gene = in_gene[in_gene['genes'].isin(wanted)]
    gene_traits = (in_gene.groupby(['genes', 'trait'])
                          .agg(pvalue=('pvalue', 'min'), n_associations=('rsID', 'size'), mapped_trait=('mapped_trait', 'first'))
                          .reset_index().rename(columns={'genes': 'gene'})
                          .sort_values(['gene', 'pvalue']))
    gene_traits.to_csv('gwas_genes.tsv', sep='\t', index=False)
    print(f'{len(gene_traits)} gene-trait rows for {gene_traits["gene"].nunique()} of {len(wanted)} genes')


if __name__ == '__main__':
    main()
