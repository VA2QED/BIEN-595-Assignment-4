<!-- @format -->

# Subproject 7 of BIEN 595 Assignment 4 (Sophia and Ali)

We are checking if disease associated SLiMs in the ELM database are depleted based on Eric Sun's [FiGs-MoD project on motif discovery](https://github.com/Eric3939/FiGS-MoD).

The files we're using can be obtained from the `download.py` script, but have been included in the repository (except for the large GWAS catalogue due to size) since there's a chance for the servers to be down.

The assignment prompt is the following:

> Look for polymorphisms, which should be more rare than expected in SLiM instances,
> and identify disease- or trait-associated variants (GWAS) overlapping instances to help
> explain the phenotype, and potentially propose a mechanistic link (e.g. if interaction is
> expected to be specific to the disease-relevant tissue, or a LMBD binding protein is
> associated with same or similar phenotype).

## How to run

Install:

```
pip install -r requirements.txt
```

All the data needed is already in the repository, except the GWAS Catalog
(only needed to rebuild the GWAS files, see below). Run everything:

```
python pipeline.py
```


Or only the analysis, using the committed `decoys.tsv`:

```
python run_stats.py
python disease_overlap.py
python case_studies.py
python make_figures.py
```

Figures go to `figures/`.

Rebuilding the variant files needs the network and is not part of `pipeline.py`.
Newer downloads can change the results slightly.
`python download.py` with no argument re-downloads every input file.

```
python gnomAD_api.py              # gnomad_missense.tsv
python download.py gwas_catalog   # gwas_catalog.tsv (750 MB)
python gwas_missense.py           # gwas_missense.tsv, gwas_genes.tsv
```
