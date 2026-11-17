# results/05_dropout — ensemble-size (dropout) analysis behind Figure 4

These are copies of the published tables. With them, Figure 4 can be redrawn without the MD data.

The copies were made on 2026-11-17 with `cp -p`, which keeps the original timestamps.
- The source of the per-protein files is `/home/jjeffy/Projects/benchmarking/NMR_analysis/NMR_data/`.
- They were made with plateau fraction **0.95** ("P95"), 100 random subsets per subset size, and seed 0.
- Running `05_dropout/1_convergence.py` then `05_dropout/2_plateau.py` on the original inputs reproduces every file here byte for byte.

| File here | Copied from | Date of original | What it is | Read by |
|---|---|---|---|---|
| `<UniProt>/convergence_summary.csv` (10 proteins) | `NMR_data/<UniProt>/<BMRB>/P95_convergence/convergence_summary.csv` | 2026-11-16 | median, 10th–90th percentile and spread of Pearson r per subset size | `06_figures/plot_convergence.py` |
| `<UniProt>/convergence_plateau.csv` (10 proteins) | `NMR_data/<UniProt>/<BMRB>/P95_convergence/convergence_plateau.csv` | 2026-11-16 | all-runs r, tolerance (SE of r) and plateau n\* per ensemble and observable | `06_figures/plot_convergence.py` |
| `plateau_strict_summary.csv` | `NMR_data/figures/convergence/ensemble_size/P95/plateau_strict_summary.csv` | 2026-11-16 19:44 | n\* of every protein, ensemble and observable | `06_figures/plot_plateau.py` |

The BMRB entries per protein are listed in `04_nmr_relaxation/proteins.csv`: A4GCJ7/16907, O30195/18477, P00282/6243, P04271/15923, P62498/18092, Q14524/30834, Q04773/15562, Q6XBY4/27594, P61926/50238 and Q15046/19993.

**Not copied:** the per-draw tables `convergence.csv`, 0.5–0.9 MB per protein (7.6 MB in total). No figure reads them. `1_convergence.py` writes them next to these files when it is run, and `2_plateau.py` reads them.

Column definitions are in `documentation/2_plateau.md`.
