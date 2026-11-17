# `results/04_nmr_relaxation/`: committed NMR relaxation results

These are small copies of existing files from the original analysis. Nothing
here was recomputed.

The copies keep the original timestamps (`cp -p`), and the folder mirrors the
layout of the NMR data folder (`<UniProt>/<BMRB entry>/analysis/`; called `new_tau_c/` in the original folders). As a
result:
- `04_nmr_relaxation/6_summary_stats.py` can run on this folder as it
  is;
- both Figure 3 scripts read from here by default.

Original locations:
- `<NMR_data>` = `/home/jjeffy/Projects/benchmarking/NMR_analysis/NMR_data`
- `<new_tau_c>` = `<NMR_data>/<UniProt>/<BMRB entry>/new_tau_c`

## Per-protein files

There are 10 proteins: A4GCJ7/16907, O30195/18477, P00282/6243, P04271/15923,
P62498/18092, Q14524/30834, Q04773/15562, Q6XBY4/27594, P61926/50238 and
Q15046/19993.

| File (under `<UniProt>/<BMRB>/analysis/`) | Original | Original date | What it is | Written by (port) | Read by |
|---|---|---|---|---|---|
| `experimental_relaxation.csv` | `<new_tau_c>/experimental_relaxation.csv` | 2026-08-18 to 11-09 | Experimental R1, R2, het-NOE per residue (from BMRB) | `04_nmr_relaxation/0_extract_experimental_data.py` | `4_estimate_tau_c.py`, `6_summary_stats.py` |
| `experimental_relaxation_corrected.csv` | `<new_tau_c>/experimental_relaxation_corrected.csv` | 2026-11-06 to 11-09 | The same table plus `R2_corrected`, `Rex`, `exchange_flag` | `04_nmr_relaxation/4_estimate_tau_c.py` | `6_summary_stats.py` (exchange flags) |
| `tau_c_results.json` | `<new_tau_c>/tau_c_results.json` | 2026-11-06 to 11-09 | τc from experimental R2/R1, residues excluded for exchange | `04_nmr_relaxation/4_estimate_tau_c.py` | `6_summary_stats.py` (cross-check) |
| `results/bioemu_relaxation.csv` | `<new_tau_c>/results/bioemu_relaxation.csv` | 2026-11-06 to 11-09 | R1, R2, NOE computed from BioEmu-seeded MD | `04_nmr_relaxation/5_compute_relaxation.py` | `6_summary_stats.py` |
| `results/af3_ensemble_relaxation.csv` | `<new_tau_c>/results/af3_ensemble_relaxation.csv` | same | Same, AF3-seeded 100 ns MD (runs 1–10) | same | same |
| `results/af3_long_relaxation.csv` | `<new_tau_c>/results/af3_long_relaxation.csv` | same | Same, AF3-seeded 1 µs MD | same | same |

## Cross-protein tables

| File | Original | Original date | What it is | Written by (port) | Read by |
|---|---|---|---|---|---|
| `summary_stats.csv` | `<NMR_data>/figures/new_tau_c/summary_stats.csv` | 2026-11-09 07:57 | Pearson r, RMSD, RMSD/σ, R² about y = x per protein × ensemble × observable (90 rows) | `04_nmr_relaxation/6_summary_stats.py` | `06_figures/plot_nmr_agreement.py`, `7_contrast_statistics.py` |
| `ensemble_contrast.csv` | `<NMR_data>/figures/new_tau_c/ensemble_contrast.csv` | 2026-11-09 07:59 | One-sided Wilcoxon test of d = mean(r_BioEmu, r_AF3) − r_long, per observable | `04_nmr_relaxation/7_contrast_statistics.py` | `06_figures/plot_nmr_contrast.py` |
| `ensemble_contrast_per_protein.csv` | `<NMR_data>/figures/new_tau_c/ensemble_contrast_per_protein.csv` | 2026-11-09 07:59 | The d values behind each test | same | same |

## Checked

The ported scripts reproduce every file here byte for byte from the original
inputs:
- the experimental tables from the BMRB `.str` files;
- τc and the exchange flags;
- the rates from the averaged correlation functions;
- the three cross-protein tables.

The two Figure 3 scripts, run on this folder, reproduce the published
`paired_methods.png` and `ensemble_contrast.png` pixel for pixel.
