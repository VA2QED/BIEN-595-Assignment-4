import io
import gzip
import zipfile
from urllib.request import urlopen

def get_file(url, OutputFile,zipped, compression_type=None):
    with urlopen(url) as response, open(OutputFile, 'wb') as f:
        if zipped:
            if compression_type == 'gzip':
                f.write(gzip.decompress(response.read()))
            elif compression_type == 'zip':
                with zipfile.ZipFile(io.BytesIO(response.read())) as z:
                    f.write(z.read(z.namelist()[0]))
        else:
            f.write(response.read())

def main():
    
    downloads = {
        'human_instances': {
            'url': 'http://elm.eu.org/instances.tsv?q=&instance_logic=true+positive&taxon=Homo+sapiens',
            'OutputFile': 'elm_instances.tsv',
            'zipped': False
        },
        'human_interactions': {
            #'url': 'http://elm.eu.org/interactions/as_tsv',
            'url': 'http://elm.eu.org/interactions/as_mitab?taxon=Homo+sapiens',
            'OutputFile': 'elm_interactions3.mitab',
            'zipped': False
        },
        'elms_index': {
            'url': 'http://elm.eu.org/elms/elms_index.tsv',
            'OutputFile': 'elms_index.tsv',
            'zipped': False
        },
        'uniprot_sequences': {
            'url': 'https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=fasta&query=%28%28proteome_canonical%3AUP000005640%29+AND+%28reviewed%3Atrue%29%29',
            'OutputFile': 'uniprot_sequences.fasta',
            'zipped': True,
            'compression_type': 'gzip'
        },
        'uniprot_humsavar': {
            'url': 'https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/variants/humsavar.txt',
            'OutputFile': 'humsavar.txt',
            'zipped': False
        },
            
        'uniprot_clinvar': {
            'url': 'https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz',
            'OutputFile': 'variant_summary.txt',
            'zipped': True,
            'compression_type': 'gzip'
        },
        'gwas_catalog': {
            'url': 'https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-associations-full.zip',
            'OutputFile': 'gwas_catalog.tsv',
            'zipped': True,
            'compression_type': 'zip'
        },
        'eric_corrected_sorted': {
            'url': 'https://raw.githubusercontent.com/Eric3939/FiGS-MoD/main/repository/elm/elm_corrected_sorted.tsv',
            'OutputFile': 'elm_corrected_sorted.tsv',
            'zipped': False
        }
    }

    for key in downloads:
        get_file(**downloads[key])
    
    
if __name__ == "__main__":
    main()
    
    
