"""Predict disordered regions (metapredict, CPU) for every protein with an ELM instance.
Output: disorder.tsv with one row per disordered region (1-based, inclusive)."""
import pandas as pd
import metapredict as meta
import re

ins = pd.read_csv('elm_corrected_sorted.tsv', sep='\t', comment='#')
accs = set(ins.UniProtID)
regexes = set(ins.Regex)
starts = set(ins.Start)
ends = set(ins.End)

seqs, acc = {}, None
for line in open('uniprot_sequences.fasta'):
    if line[0] == '>':
        acc = line.split('|')[1]
        seqs[acc] = ''
    else:
        seqs[acc] += line.strip()

rows = []
for a in sorted(accs & seqs.keys()):
    seq = seqs[a].replace('U', 'C')  # selenocysteine isn't accepted; same length
    for s, e in meta.predict_disorder_domains(seq).disordered_domain_boundaries:
        rows.append((a, s + 1, e))  # 0-based half-open -> 1-based inclusive

pd.DataFrame(rows, columns=['acc', 'start', 'end']).to_csv('disorder.tsv', sep='\t', index=False)
print(f'{len(rows)} disordered regions in {len(accs & seqs.keys())} proteins '
      f'({len(accs - seqs.keys())} accessions not in FASTA)')

# verify instances
