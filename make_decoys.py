import re
import numpy as np
import pandas as pd

decoys_per_instance = 10
buffer = 2

disorder_cutoff = 0.8

def mask(n, spans):
    m = np.zeros(n, dtype=bool)
    for start, end in spans:
        m[max(start, 0):end] = True
    return m


def pick_windows(allowed, used, length, amount, rng):
    if len(allowed) < length:
        return []
    starts = np.flatnonzero(np.convolve(allowed.astype(int), np.ones(length, dtype=int), 'valid') == length)
    rng.shuffle(starts)
    picked = []
    for s in starts:
        if len(picked) < amount and not used[s:s + length].any():
            used[s:s + length] = True
            picked.append((s + 1, s + length))
    return picked


def main():
    # load sequences
    sequences = {}
    accession = ''
    for line in open('uniprot_sequences.fasta'):
        if line[0] == '>':
            accession = line.split('|')[1]
            sequences[accession] = ''
        else:
            sequences[accession] += line.strip()
    # load instances
    instances = pd.read_csv('elm_corrected_sorted_filtered.tsv', sep='\t', comment='#')
    instances['instance_id'] = instances.index
    instances['ELMType'] = instances['ELMIdentifier'].str.split('_').str[0]
    # load disordered regions
    disorder_regions: pd.DataFrame = pd.read_csv('disorder.tsv', sep='\t', comment='#')
    
    rng = np.random.default_rng(0)
    
    
    rows = []
    for accession, group in instances.groupby('UniProtID'):
        if accession not in sequences:
            print(f'{accession}: not in FASTA, skipped')
            continue
        
        # prepare sequence and masks for the current protein
        sequence, n = sequences[accession], len(sequences[accession])
        regions: pd.DataFrame = disorder_regions[disorder_regions['acc'] == accession]
        disordered = mask(n, zip(regions['start'] - 1, regions['end']))
        blocked = mask(n, zip(group['Start'] - 1 - buffer, group['End'] + buffer)) # regions around SLiMs shouldn't be used for decoys
        used = np.zeros(n, dtype=bool) # no repeat decoys in the same region
        
        # iterate over instances for the current protein
        for i in rng.permutation(len(group)):
            inst = group.iloc[i]
            start, end = inst['Start'], inst['End']
            frac = disordered[start - 1:end].mean()
            # determine if the instance is in a disordered region
            same_state = disordered if frac >= disorder_cutoff else ~disordered
            # find all matches of the instance regex in the sequence
            hits = mask(n, (m.span(1) for m in re.finditer(f"(?=({inst['Regex']}))", sequence)))
            # create criteria for all positions that match the instance regex, decoys for a SLiM should be
            # same state, not blocked, not already used and not similar to the original motif
            decoy_criteria = same_state & ~blocked & ~used & ~hits
            decoys = pick_windows(decoy_criteria, used, end - start + 1, decoys_per_instance, rng)

            info = {'UniProtID': accession, 
                    'instance_id': inst['instance_id'],
                    'ELMIdentifier': inst['ELMIdentifier'], 
                    'ELMType': inst['ELMType'],
                    'disordered': frac >= disorder_cutoff, 
                    'disorder_frac': frac,
                    'n_decoys': len(decoys)
                    }
            rows.append({**info, 'Start': start, 'End': end, 'is_motif': True})
            rows += [{**info, 'Start': s, 'End': e, 'is_motif': False} for s, e in decoys]
    windows = pd.DataFrame(rows).sort_values(['UniProtID', 'instance_id', 'is_motif', 'Start'],
                                             ascending=[True, True, False, True])
    
    kept = windows[windows['n_decoys'] == decoys_per_instance]
    kept.to_csv('decoys.tsv', sep='\t', index=False)

    n_motifs, n_kept = windows['is_motif'].sum(), kept['is_motif'].sum()
    print(f'instances kept: {n_kept} / {n_motifs} ({n_motifs - n_kept} had fewer than {decoys_per_instance} decoys)')
    print(f'proteins kept: {kept["UniProtID"].nunique()} / {instances["UniProtID"].nunique()}')
    print(f'decoy windows: {(~kept["is_motif"]).sum()}')

if __name__ == '__main__':
    main()