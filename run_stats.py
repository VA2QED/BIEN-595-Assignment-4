import numpy as np
import pandas as pd
from scipy import stats

def main():
    rng = np.random.default_rng()
    # UniProtID	instance_id	ELMIdentifier	ELMType	disordered	disorder_frac	n_decoys	Start	End	is_motif
    windows = pd.read_csv('decoys2.tsv', sep='\t')
    windows['length'] = windows['End'] - windows['Start'] + 1
    # UniProtID       position        wildtype        mutation        allele_frequency
    gnomad_missense = pd.read_csv('gnomad_missense.tsv', sep='\t')
    per_window_variants = gnomad_missense[['UniProtID', 'position', 'allele_frequency']].copy()

    per_window_variants['log_allele_frequency'] = np.log10(per_window_variants['allele_frequency'])

    per_window_variants['bins'] = pd.cut(per_window_variants['allele_frequency'], [0, 1e-5, 1e-4, 1e-3, np.inf], labels=['0_to_1e-5', '1e-5_to_1e-4', '1e-4_to_1e-3', 'gt1e-3'])
    
    pairs = windows[['UniProtID', 'Start', 'End']].rename_axis('window_id').reset_index().merge(
        per_window_variants,
        on='UniProtID',
        how='inner'
    )
    pairs = pairs[pairs['position'].between(pairs['Start'], pairs['End'])]

    per_window = pairs.groupby('window_id')
    counts = pd.concat([
        per_window.size().rename('variants'),
        per_window['position'].nunique().rename('sites'),
        per_window['log_allele_frequency'].sum().rename('sumlog'),
        pd.get_dummies(pairs['bins']).groupby(pairs['window_id']).sum(),
    ], axis=1)
    windows = windows.join(counts.reindex(windows.index, fill_value=0))

    # UniProtID	instance_id	ELMIdentifier	ELMType	disordered	disorder_frac	n_decoys	Start	End	is_motif	length	variants	sites	sumlog	0_to_1e-5	1e-5_to_1e-4	1e-4_to_1e-3	gt1e-3
    
    motifs, decoys = windows[windows['is_motif']], windows[~windows['is_motif']]
    
    # Statistical test of if motifs have fewer variants than decoys per residue
    
    p_motif_vs_decoy_variants = stats.poisson_means_test(
        motifs['variants'].sum(), motifs['length'].sum(),
        decoys['variants'].sum(), decoys['length'].sum(),
        alternative='less'
    )
    
    print("P-value for motifs having fewer variants per residue than decoys by Poisson means test:", p_motif_vs_decoy_variants.pvalue)
    
    # Bootstrap test for how less frequent variants are in motifs compared to decoys per residue
    per_protein = windows.groupby(['UniProtID', 'is_motif'])[['variants', 'length']].sum().unstack()
    motif_variants = per_protein['variants'][True].to_numpy()
    motif_length   = per_protein['length'][True].to_numpy()
    decoy_variants = per_protein['variants'][False].to_numpy()
    decoy_length   = per_protein['length'][False].to_numpy()
    data = (motif_variants, motif_length, decoy_variants, decoy_length)

    # bootstrap passes the four arrays as separate arguments, plus axis
    def rate_ratio(motif_variants, motif_length, decoy_variants, decoy_length, axis=-1):
        motif_rate = motif_variants.sum(axis) / motif_length.sum(axis)
        decoy_rate = decoy_variants.sum(axis) / decoy_length.sum(axis)
        return motif_rate / decoy_rate

    confidence_interval = stats.bootstrap(
        data,
        statistic=rate_ratio,
        paired=True,
        n_resamples=10000,
        method='percentile',
        confidence_level=0.95,
        rng=rng,
    ).confidence_interval

    print(f"Rate ratio (motif/decoy) = {rate_ratio(*data):.3f}, "
          f"95% CI [{confidence_interval.low:.3f}, {confidence_interval.high:.3f}]")
    
    # Are motif variants rarer?
    is_motif_variant = windows.loc[pairs['window_id'], 'is_motif'].to_numpy()
    log_af = pairs['log_allele_frequency'].to_numpy()
    print('Mann-Whitney:', stats.mannwhitneyu(log_af[is_motif_variant], log_af[~is_motif_variant], alternative='less'))
    af_bins = ['0_to_1e-5', '1e-5_to_1e-4', '1e-4_to_1e-3', 'gt1e-3']
    print('Chi-square on AF bins:', stats.chi2_contingency(windows.groupby('is_motif')[af_bins].sum()).pvalue)
    
if __name__ == "__main__":
    main()