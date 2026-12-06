# 5-HT₂A and dendritic spine plasticity

**Replot of Figure 6d from Shao et al. (2025), plus a mouse-level sensitivity analysis.** The same observations are summarized two ways: first with equal weight per dendritic segment, as in the published display, then with equal weight per mouse.

![Two panels comparing dendrite- and mouse-weighted spine density trajectories](results/fig6d_reanalysis.png)

## What changes when each mouse gets equal weight?

At day 3, the wild-type psilocybin–saline contrast is **+21.0 percentage points** in the dendrite-weighted display and **+13.9 points** when each mouse gets equal weight (exploratory 95% CI **−3.3 to +31.1**). The mouse-weighted contrast in the PT 5-HT₂A knockout group is **−1.0 points** (95% CI **−11.1 to +9.0**). The direct WT-minus-KO difference in treatment contrasts is **+15.0 points** (95% CI **−3.7 to +33.6**).

The pattern is directionally similar under both weightings, but the mouse-level intervals are wide. An interval crossing zero is not evidence that the effect is absent. This sensitivity check uses the same experiment and does not reproduce or replace the authors' longitudinal mixed-effects model. The intervals are unadjusted, day-specific and exploratory; dendrite-level SEM is used for visual reproduction, not for animal-level inference.

## Reproduce

Run from the repository root with Python 3.12:

```bash
python -m venv .venv
# Activate it: source .venv/bin/activate (macOS/Linux)
# On Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python analysis.py
```

Alternatively, open [the executed notebook](fig6d_reanalysis.ipynb) in Jupyter with the same dependencies. The first run downloads two CSVs from a pinned Kwan Lab commit, checks both SHA-256 hashes, and caches them locally. No credentials or GPU required.

## Audit trail

- 197 dendritic segments across 23 mice. The WT saline / WT psilocybin / KO saline / KO psilocybin groups contain 7 / 5 / 5 / 6 mice, respectively.
- For each segment, compute `100 × (density / day −3 density − 1)`. The recomputed fractions match the released fold-change table to within `2.86 × 10⁻⁹` (maximum absolute difference, rounded).
- For the sensitivity check, average segments within each mouse and then compute group means and day-specific contrasts with unequal-variance Satterthwaite intervals.
- Output: [group summaries](results/group_summary.csv), [animal-level contrasts](results/animal_level_contrasts.csv), and [vector figure](results/fig6d_reanalysis.svg).

## Sources

- Shao, L. X., Liao, C. et al. *Psilocybin’s lasting action requires pyramidal cell types and 5-HT₂A receptors*. Nature **642**, 414–423 (2025). [DOI: 10.1038/s41586-025-08813-6](https://doi.org/10.1038/s41586-025-08813-6), Figure 6d.
- [Kwan Lab source-data repository, pinned commit](https://github.com/Kwan-Lab/shaoliao2025/tree/ccab03d5eabf24eaed869bf7177fbe01974793ed). No upstream code or input CSVs are redistributed here. This reanalysis is not affiliated with Kwan Lab.
