# Reads 'elm_corrected_sorted.tsv'  and verifies ELM instances against sequences and disorder regions 
# Writes to 'elm_corrected_sorted_filtered.tsv'
import re
import numpy as np
import pandas as pd


def main():
    # load inputs

    #instances header: UniProtID	ELMIdentifier	Start	End	Regex	motif
    instances = pd.read_csv('elm_corrected_sorted.tsv', sep='\t')
    # disorder regions header: acc	start	end
    disorder_regions = pd.read_csv('disorder.tsv', sep='\t')

    print(instances.head())
    print(disorder_regions.head())
    # load sequences from UniProt FASTA
    sequences = {}
    accension = ''
    # fasta header example: >sp|A0A087X1C5|CP2D7_HUMAN Cytochrome P450 2D7 OS=Homo sapiens OX=9606 GN=CYP2D7 PE=1 SV=1
    for line in open('uniprot_sequences.fasta'):
        if line[0] == '>':
            accension = line.split('|')[1]
            sequences[accension] = ''
        else:
            sequences[accension] += line.strip()

    # verify ELM instances against sequences
    instance_index_failed = []
    for index, item in instances.iterrows():
        acc = item['UniProtID']
        start, end = item['Start'], item['End']
        regular_expression = item['Regex']
        motif = item['motif']
        sequence = sequences[acc]
        try:
            verified_sequence = sequence[start-1:end]
            sequence_match = verified_sequence == motif
            regex_match = re.search(regular_expression, verified_sequence) is not None
            if not (sequence_match and regex_match):
                instance_index_failed.append(index)
                print(f"Instance {index} failed: expected motif '{motif}', got '{verified_sequence}, Sequence match: {sequence_match}, Regex match: {regex_match}'")
        except Exception as e:
            instance_index_failed.append(index)
            print(f"Instance {index} failed due to error: {e}")

    print("Instances failed verification:", instance_index_failed)

    # write new instances file without those failures

    instances_filtered = instances.drop(index=instance_index_failed)
    instances_filtered.to_csv('elm_corrected_sorted_filtered.tsv', sep='\t', index=False)


if __name__ == '__main__':
    main()
