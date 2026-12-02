# Reads 'decoys.tsv', 'elm_corrected_sorted_filtered.tsv', 'humsavar.txt', 'gwas_missense.tsv' and 'uniprot_sequences.fasta'
# Compares how often disease (humsavar LP/P), benign (humsavar LB/B) and GWAS missense variants fall in motifs vs decoys
# Writes 'disease_overlap_results.tsv' (one row per group and variant set)
# and 'disease_in_motifs.tsv' (every LP/P or GWAS variant inside an ELM instance, including instances without decoys)

import re
import numpy as np
import pandas as pd
from scipy import stats

THREE_TO_ONE = {'Ala': 'A', 'Arg': 'R', 'Asn': 'N', 'Asp': 'D', 'Cys': 'C', 'Gln': 'Q', 'Glu': 'E', 'Gly': 'G',
                'His': 'H', 'Ile': 'I', 'Leu': 'L', 'Lys': 'K', 'Met': 'M', 'Phe': 'F', 'Pro': 'P', 'Ser': 'S',
                'Thr': 'T', 'Trp': 'W', 'Tyr': 'Y', 'Val': 'V', 'Sec': 'U'}


def load_fasta():
    # fasta header example: >sp|A0A087X1C5|CP2D7_HUMAN Cytochrome P450 2D7 OS=Homo sapiens OX=9606 GN=CYP2D7 PE=1 SV=1
    sequences, genes = {}, {}
    accession = ''
    for line in open('uniprot_sequences.fasta'):
        if line[0] == '>':
            accession = line.split('|')[1]
            gene = re.search(r' GN=(\S+)', line)
            genes[accession] = gene.group(1) if gene else ''
            sequences[accession] = ''
        else:
            sequences[accession] += line.strip()
    return sequences, genes


def load_humsavar(sequences):
    # data starts after a line of underscores and ends at a line of dashes
    # gene name   AC         FTId        change         category dbSNP          Disease name
    # A2M         P01023     VAR_000012  p.Arg704His    LB/B     rs1800434      -
    rows, started, bad = [], False, 0
    for line in open('humsavar.txt', encoding='utf-8'):
        if line.startswith('____'):
            started = True
            continue
        if not started or not line.strip():
            continue
        if line.startswith('----'):
            break
        gene, acc, ftid, change, category, rsid, disease = line.rstrip('\n').split(maxsplit=6)
        change = re.fullmatch(r'p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})', change)
        if change is None or change[1] not in THREE_TO_ONE or change[3] not in THREE_TO_ONE:
            continue  # stop codons and anything that isn't a single substitution
        wildtype, pos, mutation = THREE_TO_ONE[change[1]], int(change[2]), THREE_TO_ONE[change[3]]
        sequence = sequences.get(acc, '')
        if pos > len(sequence) or sequence[pos - 1] != wildtype:
            bad += 1  # accession not in the canonical proteome, or position doesn't match
            continue
        rows.append((acc, pos, wildtype, mutation, category, rsid, disease.strip()))
    print(f'humsavar: {len(rows)} substitutions kept, {bad} dropped (position/residue mismatch)')
    return pd.DataFrame(rows, columns=['UniProtID', 'position', 'wildtype', 'mutation', 'category', 'rsID', 'disease'])


def in_windows(windows, variants):
    # every (window, variant) pair where the variant lies inside the window
    pairs = windows[['UniProtID', 'Start', 'End']].rename_axis('window_id').reset_index().merge(
        variants, on='UniProtID', how='inner')
    return pairs[pairs['position'].between(pairs['Start'], pairs['End'])]


def compare(group_name, set_name, windows, column, rng, alternative='two-sided'):
    motifs, decoys = windows[windows['is_motif']], windows[~windows['is_motif']]
    n_motif, n_decoy = int(motifs[column].sum()), int(decoys[column].sum())
    result = {'group': group_name, 'variants': set_name, 'motifs': len(motifs),
              'motif_variants': n_motif, 'decoy_variants': n_decoy,
              'motif_residues': int(motifs['length'].sum()), 'decoy_residues': int(decoys['length'].sum())}
    if n_motif + n_decoy == 0:
        return result

    # Exact version of the Poisson test, two-sided: disease variants are expected to be enriched, benign ones depleted
    # (make_figures.py uses 'less' for gnomAD, as in run_stats.py)
    share = result['motif_residues'] / (result['motif_residues'] + result['decoy_residues'])
    result['p_value'] = stats.binomtest(n_motif, n_motif + n_decoy, share, alternative=alternative).pvalue

    # Rate ratio with a bootstrap over proteins, as in run_stats.py
    per_protein = windows.groupby(['UniProtID', 'is_motif'])[[column, 'length']].sum().unstack()
    data = (per_protein[column][True].to_numpy(), per_protein['length'][True].to_numpy(),
            per_protein[column][False].to_numpy(), per_protein['length'][False].to_numpy())

    def rate_ratio(motif_variants, motif_length, decoy_variants, decoy_length, axis=-1):
        motif_rate = motif_variants.sum(axis) / motif_length.sum(axis)
        decoy_rate = decoy_variants.sum(axis) / decoy_length.sum(axis)
        return motif_rate / decoy_rate

    with np.errstate(divide='ignore', invalid='ignore'):  # resamples with no decoy variants give inf
        result['rate_ratio'] = rate_ratio(*data)
        confidence_interval = stats.bootstrap(data, statistic=rate_ratio, paired=True, n_resamples=10000,
                                              method='percentile', confidence_level=0.95, rng=rng).confidence_interval
    result['ci_low'], result['ci_high'] = confidence_interval.low, confidence_interval.high
    return result


def main():
    rng = np.random.default_rng(0)
    sequences, genes = load_fasta()

    # variant sets, one row per distinct variant
    humsavar = load_humsavar(sequences)
    gwas = pd.read_csv('gwas_missense.tsv', sep='\t')
    variant_sets = {
        'pathogenic': humsavar[humsavar['category'] == 'LP/P'].drop_duplicates(['UniProtID', 'position', 'mutation']),
        'benign': humsavar[humsavar['category'] == 'LB/B'].drop_duplicates(['UniProtID', 'position', 'mutation']),
        'gwas': gwas.drop_duplicates(['UniProtID', 'position', 'rsID']),
    }

    # UniProtID	instance_id	ELMIdentifier	ELMType	disordered	disorder_frac	n_decoys	Start	End	is_motif
    windows = pd.read_csv('decoys.tsv', sep='\t')
    windows['length'] = windows['End'] - windows['Start'] + 1
    for name, variants in variant_sets.items():
        pairs = in_windows(windows, variants[['UniProtID', 'position']])
        windows[name] = pairs.groupby('window_id').size().reindex(windows.index, fill_value=0)

    groups = {
        'All': windows,
        'Disordered': windows[windows['disordered']],
        'Ordered': windows[~windows['disordered']],
    }
    results = pd.DataFrame([compare(group_name, set_name, group, set_name, rng)
                            for group_name, group in groups.items() for set_name in variant_sets])
    results.to_csv('disease_overlap_results.tsv', sep='\t', index=False)
    with pd.option_context('display.width', 200, 'display.max_columns', None):
        print(results.round(4).to_string(index=False))

    # list disease and GWAS variants in all verified instances, not only those with decoys
    instances = pd.read_csv('elm_corrected_sorted_filtered.tsv', sep='\t')
    instances['instance_id'] = instances.index  # same id as make_decoys.py
    hits = pd.concat([
        variant_sets['pathogenic'].assign(source='humsavar', phenotype=lambda d: d['disease']),
        gwas.assign(source='GWAS', category='GWAS', phenotype=lambda d: d['trait']),
    ])[['UniProtID', 'position', 'wildtype', 'mutation', 'source', 'category', 'rsID', 'phenotype', 'pvalue']]
    found = in_windows(instances[['UniProtID', 'Start', 'End']], hits)
    found = instances.loc[found['window_id']].reset_index(drop=True).join(
        found.drop(columns=['window_id', 'UniProtID', 'Start', 'End']).reset_index(drop=True))
    found.insert(1, 'gene', found['UniProtID'].map(genes))

    # does the substitution destroy the regex match? (verify_ELM_instances.py checks the window the same way)
    def breaks(row):
        i = row['position'] - row['Start']
        mutant = row['motif'][:i] + row['mutation'] + row['motif'][i + 1:]
        return re.search(row['Regex'], mutant) is None
    found['breaks_regex'] = found.apply(breaks, axis=1)
    found['in_stats'] = found['instance_id'].isin(windows['instance_id'])
    found = found.sort_values(['UniProtID', 'Start', 'position', 'source'])
    found.to_csv('disease_in_motifs.tsv', sep='\t', index=False)

    # an rsID can have several alleles, so GWAS rows are counted by site
    for source, rows in found.groupby('source'):
        print(f'{source}: {rows[["UniProtID", "position", "mutation"]].drop_duplicates().shape[0]} substitutions at '
              f'{rows[["UniProtID", "position"]].drop_duplicates().shape[0]} residues in '
              f'{rows["instance_id"].nunique()} instances of {rows["UniProtID"].nunique()} proteins; '
              f'{rows["breaks_regex"].mean():.0%} of rows break the regex')


if __name__ == '__main__':
    main()
