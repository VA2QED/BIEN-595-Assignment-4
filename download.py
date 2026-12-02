# Downloads the input files from their sources
# Writes 'uniprot_sequences.fasta', 'humsavar.txt', 'elm_corrected_sorted.tsv', 'elm_interactions.tsv' and 'gwas_catalog.tsv'
# Everything except 'gwas_catalog.tsv' (750 MB) is already in the repository
# Usage: python download.py              (all files)
#        python download.py gwas_catalog (only the named files)

import io
import sys
import gzip
import zipfile
from urllib.request import urlopen

DOWNLOADS = {
    'uniprot_sequences': {  # reviewed human proteome, canonical sequences
        'url': 'https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=fasta&query=%28%28proteome_canonical%3AUP000005640%29+AND+%28reviewed%3Atrue%29%29',
        'output_file': 'uniprot_sequences.fasta',
        'compression': 'gzip',
    },
    'humsavar': {
        'url': 'https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/variants/humsavar.txt',
        'output_file': 'humsavar.txt',
    },
    'elm_instances': {  # Eric's corrected ELM instances
        'url': 'https://raw.githubusercontent.com/Eric3939/FiGS-MoD/main/repository/elm/elm_corrected_sorted.tsv',
        'output_file': 'elm_corrected_sorted.tsv',
    },
    'elm_interactions': {  # all species; the scripts keep the human ones
        'url': 'http://elm.eu.org/interactions/as_tsv',
        'output_file': 'elm_interactions.tsv',
    },
    'gwas_catalog': {
        'url': 'https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-associations-full.zip',
        'output_file': 'gwas_catalog.tsv',
        'compression': 'zip',
    },
}


def get_file(url, output_file, compression=None):
    with urlopen(url) as response:
        data = response.read()
    if compression == 'gzip':
        data = gzip.decompress(data)
    elif compression == 'zip':
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            data = z.read(z.namelist()[0])
    with open(output_file, 'wb') as f:
        f.write(data)
    print(f'wrote {output_file}')


def main(names=None):
    for name in names or DOWNLOADS:
        get_file(**DOWNLOADS[name])


if __name__ == '__main__':
    main(sys.argv[1:])
