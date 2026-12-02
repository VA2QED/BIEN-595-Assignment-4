# Reads 'disease_in_motifs.tsv', 'elm_interactions.tsv', 'humsavar.txt', 'gwas_genes.tsv' and 'uniprot_sequences.fasta'
# For each disease or GWAS variant in an ELM instance, lists the instance's human binding partners from ELM
# and the partners' own disease variants (humsavar LP/P) and GWAS traits, to look for a shared phenotype
# Writes 'case_candidates.tsv' (one row per variant and partner)

import re
import pandas as pd
from disease_overlap import load_fasta, load_humsavar

# words too generic to count as a shared phenotype
STOPWORDS = {'disease', 'disorder', 'syndrome', 'type', 'with', 'without', 'and', 'the', 'autosomal', 'dominant',
             'recessive', 'level', 'levels', 'measurement', 'count', 'trait', 'response', 'risk', 'early', 'onset',
             'late', 'adult', 'protein', 'blood', 'serum', 'plasma', 'cell', 'cells', 'familial', 'hereditary',
             'congenital', 'deficiency', 'abnormality', 'other', 'body', 'human', 'related'}


def words(text):
    # content words, without MIM numbers and abbreviations in brackets
    text = re.sub(r'\[MIM:\d+\]|\([^)]*\)', ' ', str(text).lower())
    return {w for w in re.findall(r'[a-z]{4,}', text) if w not in STOPWORDS}


def main():
    sequences, genes = load_fasta()
    variants = pd.read_csv('disease_in_motifs.tsv', sep='\t')

    # Elm	Domain	interactorElm	interactorDomain	StartElm	StopElm	StartDomain	StopDomain	...	PMID	taxonomyElm	taxonomyDomain
    interactions = pd.read_csv('elm_interactions.tsv', sep='\t')
    human = interactions['taxonomyElm'].str.startswith('9606(') & interactions['taxonomyDomain'].str.startswith('9606(')
    interactions = interactions[human].copy()
    interactions['partner'] = interactions['interactorDomain'].str.split('-').str[0]  # drop isoform suffix
    # P62158 (calmodulin) is the only partner accession missing from the proteome; UniProt split it into CALM1-3
    interactions['partner'] = interactions['partner'].replace({'P62158': 'P0DP23'})

    # partner phenotypes: Mendelian disease variants (humsavar) and GWAS traits of SNPs inside the gene
    humsavar = load_humsavar(sequences)
    partner_diseases = (humsavar[humsavar['category'] == 'LP/P'].groupby('UniProtID')['disease']
                        .agg(lambda d: '; '.join(sorted(set(d) - {'-'}))))
    gwas_genes = pd.read_csv('gwas_genes.tsv', sep='\t')
    partner_traits = gwas_genes.groupby('gene')['trait'].agg(lambda t: '; '.join(t.head(15)))  # strongest first

    # collapse to one row per variant in an instance, joining phenotypes from humsavar and GWAS
    keys = ['UniProtID', 'gene', 'instance_id', 'ELMIdentifier', 'Start', 'End', 'motif', 'Regex',
            'position', 'wildtype', 'mutation', 'breaks_regex', 'in_stats']
    per_variant = variants.groupby(keys, dropna=False).agg(
        sources=('source', lambda s: ','.join(sorted(set(s)))),
        rsID=('rsID', lambda r: ','.join(sorted(set(r.dropna()) - {'-'}))),
        phenotype=('phenotype', lambda p: '; '.join(dict.fromkeys(p))),
        best_gwas_p=('pvalue', 'min'),
    ).reset_index()

    # match ELM interactions on protein, motif class and overlapping coordinates
    # (ELM and Eric's corrected coordinates differ for a few instances)
    pairs = per_variant.merge(interactions, left_on=['UniProtID', 'ELMIdentifier'],
                              right_on=['interactorElm', 'Elm'], how='left')
    overlaps = (pairs['StartElm'] <= pairs['End']) & (pairs['StopElm'] >= pairs['Start'])
    pairs.loc[~overlaps, ['partner', 'Domain', 'PMID']] = None
    pairs = pairs.drop_duplicates(keys + ['partner']).copy()
    # keep variants with no matched partner once, with empty partner columns
    has_partner = pairs.groupby(keys)['partner'].transform(lambda p: p.notna().any())
    pairs = pairs[pairs['partner'].notna() | ~has_partner]

    pairs['partner_gene'] = pairs['partner'].map(genes)
    pairs['partner_diseases'] = pairs['partner'].map(partner_diseases)
    pairs['partner_gwas_traits'] = pairs['partner_gene'].map(partner_traits)
    # self-interactions (e.g. IRF6 dimers) trivially share the phenotype, so they're left blank
    pairs['shared_words'] = [
        '' if partner == accession else ', '.join(sorted(words(phenotype) & (words(diseases) | words(traits))))
        for accession, partner, phenotype, diseases, traits in zip(
            pairs['UniProtID'], pairs['partner'], pairs['phenotype'],
            pairs['partner_diseases'].fillna(''), pairs['partner_gwas_traits'].fillna(''))]

    columns = keys + ['sources', 'rsID', 'phenotype', 'best_gwas_p', 'partner', 'partner_gene', 'Domain', 'PMID',
                      'partner_diseases', 'partner_gwas_traits', 'shared_words']
    pairs = pairs[columns].rename(columns={'Domain': 'partner_domain', 'PMID': 'interaction_pmids'})
    pairs = pairs.sort_values(['shared_words', 'breaks_regex', 'UniProtID', 'position'],
                              ascending=[False, False, True, True], key=lambda c: c.str.len() if c.name == 'shared_words' else c)
    pairs.to_csv('case_candidates.tsv', sep='\t', index=False)

    variant_rows = pairs.drop_duplicates(keys)
    print(f'{len(variant_rows)} variants in instances; {variant_rows["partner"].notna().sum()} with a human ELM partner; '
          f'{(pairs["shared_words"] != "").sum()} variant-partner rows with a shared phenotype word')


if __name__ == '__main__':
    main()
