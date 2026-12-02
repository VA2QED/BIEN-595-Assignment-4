# Reads 'decoys.tsv', 'gnomad_missense.tsv' and 'disease_overlap_results.tsv'
# Writes to 'figures/', each as .png and .pdf:
#   fig1_af_bins          gnomAD rate ratio for each allele-frequency bin, disordered vs ordered
#   fig2_motif_types      gnomAD rate ratio for each ELM motif type, disordered instances
#   fig3_main_results     gnomAD rate ratio and allele-frequency shift for all / disordered / ordered
#   fig4_disease_variants gnomAD, pathogenic, benign and GWAS rate ratios side by side

import os
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from disease_overlap import in_windows, compare

BLUE, ORANGE, PURPLE, GRAY = '#257de0', '#f47230', '#7a4ec2', '#9c9c9c'
TEXT, TEXT_SECONDARY, GRID = '#191919', '#666666', '#e5e5e5'
AF_BINS = [0, 1e-5, 1e-4, 1e-3, 1]
AF_LABELS = ['≤ 1e-5', '1e-5 to 1e-4', '1e-4 to 1e-3', '> 1e-3']


def set_style():
    plt.rcParams.update({
        'font.size': 9, 'text.color': TEXT, 'axes.labelcolor': TEXT, 'axes.edgecolor': TEXT_SECONDARY,
        'axes.spines.top': False, 'axes.spines.right': False, 'xtick.color': TEXT_SECONDARY,
        'ytick.color': TEXT_SECONDARY, 'xtick.labelcolor': TEXT, 'ytick.labelcolor': TEXT,
        'legend.frameon': False, 'savefig.dpi': 300, 'savefig.bbox': 'tight',
    })


def save(fig, name):
    for extension in ['png', 'pdf']:
        fig.savefig(f'figures/{name}.{extension}')
    plt.close(fig)
    print(f'wrote figures/{name}')


def format_p(p):
    return 'p < 1e-4' if p < 1e-4 else f'p = {p:.2g}'


def af_shift(windows, rng):
    # D = mean log10 allele frequency of motif variants minus that of decoy variants, bootstrap over proteins
    per_protein = windows.groupby(['UniProtID', 'is_motif'])[['gnomad', 'sumlog']].sum().unstack()
    data = (per_protein['sumlog'][True].to_numpy(), per_protein['gnomad'][True].to_numpy(),
            per_protein['sumlog'][False].to_numpy(), per_protein['gnomad'][False].to_numpy())

    def shift(motif_sumlog, motif_variants, decoy_sumlog, decoy_variants, axis=-1):
        return motif_sumlog.sum(axis) / motif_variants.sum(axis) - decoy_sumlog.sum(axis) / decoy_variants.sum(axis)

    confidence_interval = stats.bootstrap(data, statistic=shift, paired=True, n_resamples=10000,
                                          method='percentile', confidence_level=0.95, rng=rng).confidence_interval
    return shift(*data), confidence_interval.low, confidence_interval.high


def interval(ax, value, low, high, y, color, horizontal=True, label=None):
    # point with a 95% range, drawn horizontally (y is the row) or vertically (y is the column)
    if horizontal:
        ax.errorbar(value, y, xerr=[[value - low], [high - value]], fmt='o', color=color, markersize=6,
                    markeredgecolor='white', elinewidth=1.8, label=label)
    else:
        ax.errorbar(y, value, yerr=[[value - low], [high - value]], fmt='o', color=color, markersize=6,
                    markeredgecolor='white', elinewidth=1.8, label=label)


def fig1_af_bins(groups, rng):
    fig, ax = plt.subplots(figsize=(5.8, 3.6))
    for offset, (name, color) in zip([-0.1, 0.1], [('Disordered', BLUE), ('Ordered', ORANGE)]):
        windows = groups[name]
        for i, label in enumerate(AF_LABELS):
            result = compare(name, label, windows, label, rng, alternative='less')
            interval(ax, result['rate_ratio'], result['ci_low'], result['ci_high'], i + offset, color,
                     horizontal=False, label=f'{name} instances (n = {result["motifs"]:,})' if i == 0 else None)
    ax.axhline(1, color=TEXT_SECONDARY, linestyle='--', linewidth=1)
    ax.axvline(2.5, color=TEXT_SECONDARY, linestyle=':', linewidth=1)
    ax.text(2.45, ax.get_ylim()[1], 'AF = 0.1%', ha='right', va='top', color=TEXT_SECONDARY)
    ax.set_xticks(range(len(AF_LABELS)), AF_LABELS)
    ax.yaxis.grid(color=GRID)
    ax.set_axisbelow(True)
    ax.set_xlabel('gnomAD allele frequency (AF)')
    ax.set_ylabel('Rate ratio R (motif / decoy)\nbelow 1 = fewer variants in motifs')
    ax.set_title('Missense variant depletion in ELM instances, by allele frequency')
    ax.legend(loc='upper left')
    save(fig, 'fig1_af_bins')


def fig2_motif_types(groups, rng):
    windows = groups['Disordered']
    overall = compare('Disordered', 'gnomad', windows, 'gnomad', rng, alternative='less')
    results = [compare(motif_type, 'gnomad', group, 'gnomad', rng, alternative='less')
               for motif_type, group in windows.groupby('ELMType')]
    results = sorted(results, key=lambda r: r['rate_ratio'], reverse=True)  # strongest depletion on top

    fig, ax = plt.subplots(figsize=(6.6, 3.0))
    for y, result in enumerate(results):
        interval(ax, result['rate_ratio'], result['ci_low'], result['ci_high'], y, BLUE)
        ax.text(1.04, y, f'{result["rate_ratio"]:.2f} [{result["ci_low"]:.2f}, {result["ci_high"]:.2f}], '
                         f'{format_p(result["p_value"])}', transform=ax.get_yaxis_transform(),
                va='center', color=TEXT_SECONDARY)
    ax.text(1.04, len(results) - 0.4, 'R [95% CI], p', transform=ax.get_yaxis_transform(), fontweight='bold')
    ax.axvline(1, color=TEXT_SECONDARY, linestyle='--', linewidth=1)
    ax.axvline(overall['rate_ratio'], color=BLUE, linestyle=':', linewidth=1)
    ax.text(overall['rate_ratio'], len(results) - 0.4, f'all disordered: {overall["rate_ratio"]:.2f} ',
            ha='right', color=TEXT_SECONDARY, fontsize=8)
    ax.set_yticks(range(len(results)), [f'{r["group"]} (n = {r["motifs"]:,})' for r in results])
    ax.set_ylim(-0.6, len(results) - 0.1)
    ax.xaxis.grid(color=GRID)
    ax.set_axisbelow(True)
    ax.set_xlabel('Rate ratio R (motif / decoy); below 1 = fewer variants in motifs')
    ax.set_title('Depletion by ELM motif type (disordered instances)', loc='left')
    save(fig, 'fig2_motif_types')


def fig3_main_results(groups, rng):
    names = list(groups)[::-1]  # All on top
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.0, 2.8), sharey=True)
    for y, name in enumerate(names):
        result = compare(name, 'gnomad', groups[name], 'gnomad', rng, alternative='less')
        interval(left, result['rate_ratio'], result['ci_low'], result['ci_high'], y, BLUE)
        interval(right, *af_shift(groups[name], rng), y, BLUE)
    left.set_yticks(range(len(names)), [f'{name}\n(n = {groups[name]["is_motif"].sum():,})' for name in names])
    for ax, null in [(left, 1), (right, 0)]:
        ax.axvline(null, color=TEXT_SECONDARY, linestyle='--', linewidth=1)
        ax.xaxis.grid(color=GRID)
        ax.set_axisbelow(True)
    left.set_title('A. Variant rate ratio R', loc='left')
    left.set_xlabel('R = variant rate, motif / decoy\nbelow 1 = fewer variants in motifs')
    right.set_title('B. Allele-frequency shift D', loc='left')
    right.set_xlabel('D = mean log10 AF, motif − decoy\nbelow 0 = motif variants rarer')
    save(fig, 'fig3_main_results')


def fig4_disease_variants(groups, rng):
    results = pd.read_csv('disease_overlap_results.tsv', sep='\t')
    gnomad = pd.DataFrame([compare(name, 'gnomad', group, 'gnomad', rng, alternative='less')
                           for name, group in groups.items()])
    results = pd.concat([gnomad, results])
    series = [('gnomad', 'gnomAD (population)', BLUE), ('benign', 'Benign (humsavar LB/B)', GRAY),
              ('pathogenic', 'Pathogenic (humsavar LP/P)', ORANGE), ('gwas', 'GWAS missense hits', PURPLE)]
    names = list(groups)[::-1]

    fig, ax = plt.subplots(figsize=(6.0, 3.6))
    for offset, (key, label, color) in zip([0.27, 0.09, -0.09, -0.27], series):
        for y, name in enumerate(names):
            row = results[(results['group'] == name) & (results['variants'] == key)].iloc[0]
            interval(ax, row['rate_ratio'], row['ci_low'], row['ci_high'], y + offset, color,
                     label=f'{label}' if y == 0 else None)
            ax.text(max(row['ci_high'], 1) * 1.06, y + offset, f'{int(row["motif_variants"]):,}', va='center',
                    fontsize=7, color=TEXT_SECONDARY)
    ax.set_xscale('log')
    ax.set_xticks([0.25, 0.5, 1, 2, 4, 8], ['0.25', '0.5', '1', '2', '4', '8'])
    ax.minorticks_off()
    ax.axvline(1, color=TEXT_SECONDARY, linestyle='--', linewidth=1)
    for y in np.arange(len(names) - 1) + 0.5:
        ax.axhline(y, color=GRID, linewidth=0.8)
    ax.set_yticks(range(len(names)), [f'{name}\n(n = {groups[name]["is_motif"].sum():,})' for name in names])
    ax.set_ylim(-0.5, len(names) - 0.5)
    ax.set_xlabel('Rate ratio (motif / decoy, per residue), log scale\nnumbers = variants in motifs')
    ax.set_title('Variants in ELM motifs vs decoys', loc='left')
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles, labels, loc='upper center', bbox_to_anchor=(0.5, -0.25), ncol=2)
    save(fig, 'fig4_disease_variants')


def main():
    rng = np.random.default_rng(0)
    set_style()
    os.makedirs('figures', exist_ok=True)

    # UniProtID	instance_id	ELMIdentifier	ELMType	disordered	disorder_frac	n_decoys	Start	End	is_motif
    windows = pd.read_csv('decoys.tsv', sep='\t')
    windows['length'] = windows['End'] - windows['Start'] + 1
    gnomad = pd.read_csv('gnomad_missense.tsv', sep='\t')
    gnomad['af_bin'] = pd.cut(gnomad['allele_frequency'], AF_BINS, labels=AF_LABELS, include_lowest=True)
    gnomad['log_allele_frequency'] = np.log10(gnomad['allele_frequency'])

    # variant counts per window: all gnomAD variants, the sum of their log10 AF, and each AF bin
    pairs = in_windows(windows, gnomad[['UniProtID', 'position', 'af_bin', 'log_allele_frequency']])
    per_window = pairs.groupby('window_id')
    windows['gnomad'] = per_window.size().reindex(windows.index, fill_value=0)
    windows['sumlog'] = per_window['log_allele_frequency'].sum().reindex(windows.index, fill_value=0)
    for label in AF_LABELS:
        windows[label] = pairs[pairs['af_bin'] == label].groupby('window_id').size().reindex(windows.index, fill_value=0)

    groups = {
        'All': windows,
        'Disordered': windows[windows['disordered']],
        'Ordered': windows[~windows['disordered']],
    }
    fig1_af_bins(groups, rng)
    fig2_motif_types(groups, rng)
    fig3_main_results(groups, rng)
    fig4_disease_variants(groups, rng)


if __name__ == '__main__':
    main()
