"""Replot Shao et al. (2025) Fig. 6d and compare weighting by dendrite vs mouse."""
import argparse
import hashlib
from pathlib import Path
from urllib.request import urlopen

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import t

COMMIT = 'ccab03d5eabf24eaed869bf7177fbe01974793ed'
DATA_URL = f'https://raw.githubusercontent.com/Kwan-Lab/shaoliao2025/{COMMIT}/Data_for_2P_structure/5ht_2a_KO_DATA_in_main_figure_and_extend_figures'
FILES = {
    'rawvalues': '38db18813d9c2a4703a7a47d0853db56848bea92aa89303cae0e14221299e316',
    'foldchange': 'e144abad1893317ea1ff98a58dcbe90d43fc21e58bd950ad905073768a40220b',
}
DAYS = ['day_-3', 'day_-1', 'day_1', 'day_3']
GROUPS = {
    ('c57', 'saline'): ('WT · saline', '#768494', 49, 7),
    ('c57', 'psilocybin'): ('WT · psilocybin', '#A85200', 49, 5),
    ('ko', 'saline'): ('PT 5-HT₂A KO · saline', '#555374', 31, 5),
    ('ko', 'psilocybin'): ('PT 5-HT₂A KO · psilocybin', '#007599', 68, 6),
}


def load_tables(cache):
    cache.mkdir(parents=True, exist_ok=True)
    tables = []
    for kind, expected in FILES.items():
        name = f'gfp_2p_psilocybin_pt_5ht2ako_spine_density_{kind}_20240608.csv'
        path = cache / name
        if not path.exists():
            with urlopen(f'{DATA_URL}/{name}', timeout=30) as response:
                payload = response.read()
        else:
            payload = path.read_bytes()
        if hashlib.sha256(payload).hexdigest() != expected:
            raise ValueError(f'Checksum mismatch: {path}')
        if not path.exists():
            path.write_bytes(payload)
        tables.append(pd.read_csv(path))
    return tables


def normalized(raw, upstream):
    keys = [col for col in raw if col not in DAYS]
    pd.testing.assert_frame_equal(raw[keys], upstream[keys])
    if len(raw) != 197 or raw.duplicated(['mouse_id', 'fov']).any():
        raise ValueError('Unexpected segment count or duplicate mouse/FOV key')
    if not np.isfinite(raw[DAYS].to_numpy()).all() or (raw[DAYS[0]] <= 0).any():
        raise ValueError('Non-finite density or nonpositive baseline')
    if raw.groupby('mouse_id')[['genotype', 'treatment']].nunique().gt(1).any().any():
        raise ValueError('An animal appears in more than one group')
    values = raw[DAYS].div(raw[DAYS[0]], axis=0).sub(1.0)
    np.testing.assert_allclose(values, upstream[DAYS], rtol=0, atol=3e-9)
    result = raw[['genotype', 'treatment', 'mouse_id', 'fov']].join(values * 100)
    for (genotype, treatment), (_, _, segments, mice) in GROUPS.items():
        group = result[(result.genotype == genotype) & (result.treatment == treatment)]
        if (len(group), group.mouse_id.nunique()) != (segments, mice):
            raise ValueError(f'Unexpected group sizes: {genotype}, {treatment}')
    return result, float(np.max(np.abs(values.to_numpy() - upstream[DAYS].to_numpy())))


def summarise(segments, mice):
    records = []
    for level, frame in [('Dendrite', segments), ('Mouse', mice)]:
        for (g, tr), group in frame.groupby(['genotype', 'treatment']):
            for day in DAYS:
                x = group[day]
                records.append(dict(level=level, genotype=g, treatment=tr,
                                    day=int(day[4:]), n=len(x), mean_pct=x.mean(), sem_pct=x.sem()))
    return pd.DataFrame(records)


def contrast(arrays, signs):
    """Independent animal means; unequal variance, Satterthwaite interval."""
    estimate = sum(sign * x.mean() for sign, x in zip(signs, arrays))
    components = np.array([x.var(ddof=1) / len(x) for x in arrays])
    df = components.sum() ** 2 / sum(v**2 / (len(x)-1) for v, x in zip(components, arrays))
    half_width = t.ppf(.975, df) * np.sqrt(components.sum())
    return float(estimate), float(estimate - half_width), float(estimate + half_width)


def sensitivity(mice):
    rows = []
    for day in DAYS[2:]:
        def pick(g, tr):
            return mice.loc[(mice.genotype == g) & (mice.treatment == tr), day].to_numpy()
        wt = [pick('c57', 'psilocybin'), pick('c57', 'saline')]
        ko = [pick('ko', 'psilocybin'), pick('ko', 'saline')]
        for label, arrays, signs in [
            ('WT: psilocybin − saline', wt, [1, -1]),
            ('KO: psilocybin − saline', ko, [1, -1]),
            ('WT treatment difference − KO treatment difference', wt + ko, [1, -1, -1, 1]),
        ]:
            effect, low, high = contrast(arrays, signs)
            rows.append(dict(day=int(day[4:]), contrast=label,
                             estimate_pp=effect, ci95_low_pp=low, ci95_high_pp=high))
    return pd.DataFrame(rows)


def plot(summary, out):
    with plt.rc_context({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
                         'axes.spines.right':False,'axes.labelcolor':'#18253A','text.color':'#18253A',
                         'svg.fonttype':'path','svg.hashsalt':'kwan-fig6d'}):
        fig, axes = plt.subplots(1, 2, sharey=True, figsize=(10, 4.7))
        fig.subplots_adjust(left=.10, right=.97, top=.75, bottom=.26, wspace=.16)
        fig.text(.10, .94, '5-HT₂A and dendritic spine plasticity', fontsize=20, fontweight='bold')
        fig.text(.10, .88, 'Shao et al., Nature (2025) · Figure 6d replot and mouse-level sensitivity check',
                 fontsize=10, color='#4C586D')
        for ax, level, title in zip(axes, ['Dendrite', 'Mouse'],
                ['A   Dendrite-weighted replot', 'B   Each mouse weighted equally']):
            ax.set_title(title, loc='left', fontweight='bold', fontsize=11, pad=12)
            ax.axhline(0, color='#A8B1BE', lw=.8)
            ax.grid(axis='y', color='#E5E8ED', linewidth=.7)
            ax.set_axisbelow(True)
            for (g, tr), (label, color, _, _) in GROUPS.items():
                group = summary[(summary.level == level) & (summary.genotype == g) &
                                (summary.treatment == tr)].sort_values('day')
                ax.errorbar(range(4), group.mean_pct, yerr=group.sem_pct, color=color,
                            marker='o' if tr == 'psilocybin' else 's', markersize=4, capsize=3,
                            linestyle='-' if tr == 'psilocybin' else '--', linewidth=1.5, label=label)
            ax.set_xticks(range(4), ['−3', '−1', '1', '3'])
            ax.set_xlabel('Imaging day')
            ax.set_xlim(-.15, 3.15)
        axes[0].set_ylabel('Change from day −3 (%)')
        handles, labels = axes[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(.54,.085), ncol=4, frameon=False,
                   fontsize=8.5, handlelength=2.8)
        fig.text(.10, .055, 'Points: group means. Error bars: ±1 SEM across dendrites (A) or mice (B).',
                 fontsize=8.5, color='#4C586D')
        fig.savefig(out / 'fig6d_reanalysis.png', dpi=200)
        fig.savefig(out / 'fig6d_reanalysis.svg', metadata={'Date': None})
        plt.close(fig)


def run(cache, out):
    out.mkdir(parents=True, exist_ok=True)
    segments, error = normalized(*load_tables(cache))
    mice = segments.groupby(['genotype','treatment','mouse_id'], as_index=False)[DAYS].mean()
    summary = summarise(segments, mice)
    effects = sensitivity(mice)
    summary.to_csv(out / 'group_summary.csv', index=False, float_format='%.6f')
    effects.to_csv(out / 'animal_level_contrasts.csv', index=False, float_format='%.6f')
    plot(summary, out)
    print(f'Audit: {len(segments)} segments, {len(mice)} mice; maximum normalization discrepancy: {error:.3g} (fraction).')
    print(effects.round(2).to_string(index=False))
    return summary, effects


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache', type=Path, default=Path('.data-cache'))
    parser.add_argument('--out', type=Path, default=Path('results'))
    args = parser.parse_args()
    run(args.cache, args.out)
