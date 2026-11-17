# ensemble-chooser

Analysis code to reproduce the data and figures from "Choosing ensemble size and length for unbiased molecular dynamics simulation".

We analyzed randomly selected proteins through a systematic benchmark of three different simulation techniques: a single long trajectory, an ensemble from a single starting structure, and an ensemble from diverse starting structures. The simulations are compared in two ways:

- **Conformational sampling:** which conformations each ensemble visits (pairwise backbone RMSD, overlap between ensembles, UMAP maps).
- **NMR relaxation:** backbone ¹⁵N R₁, R₂ and het-NOE back-calculated from MD and compared with experimental BMRB data, and how many runs an ensemble needs before that agreement stops improving.

| Ensemble | Starting structures | Runs per protein |
|---|---|---|
| BioEmu-initialized MD | a different BioEmu sample for every run | up to 50 |
| AF3-initialized MD, 100 ns | the AF3 model | 10 |
| AF3-initialized MD, 1 µs | the AF3 model | 1 |

## Making the figures

Every figure can be redrawn from the small files in [`results/`](results/), without the raw trajectories. Each script in [`06_figures/`](06_figures/) draws one type of figure for any proteins you choose. Run from the repository root; figures go to `figures/`, and `--help` lists the options.

| Script | What it plots |
|---|---|
| `plot_umap.py` | UMAP maps of each protein's conformations, coloured by ensemble and by time in the run |
| `plot_overlap.py` | how much of one ensemble lies within 3 Å of another, one point per protein |
| `plot_nmr_agreement.py` | how well each ensemble reproduces the experimental R₁, R₂ and het-NOE, per protein |
| `plot_nmr_contrast.py` | whether the multi-run ensembles agree better with experiment than the single long run |
| `plot_convergence.py` | how agreement with experiment changes as more runs are pooled |
| `plot_plateau.py` | how many runs each protein needs before that agreement stops improving |

For example: `python 06_figures/plot_umap.py --proteins O30195 P00282`.

## Rebuilding the results from the raw data

The raw data (trajectories, starting structures and BMRB files) are on Zenodo: zenodoLinkPlsceHolder. Run the folders in numbered order:

| Folder | Step |
|---|---|
| [`01_selection/`](01_selection/) | random selection of the proteins |
| [`02_simulation/`](02_simulation/) | MD setup (`setup_md.sh`), production (`run_prod.sh`) and parameter files (`mdp/`) |
| [`03_conformational_sampling/`](03_conformational_sampling/) | backbone extraction, overlap between ensembles, UMAP |
| [`04_nmr_relaxation/`](04_nmr_relaxation/) | experimental data, N–H vectors, C(t), τc, R₁/R₂/NOE, comparison with experiment |
| [`05_dropout/`](05_dropout/) | agreement against ensemble size and its plateau |

Each script starts with a short description of its inputs, outputs and usage, and has a full page in [`documentation/`](documentation/). Each folder in `results/` has a README saying where its files came from.

## Requirements

Python 3.10 with numpy 2.2.3, scipy 1.15.2, pandas 2.2.3 and matplotlib 3.10.3 for the figures; MDAnalysis 2.9.0 and umap-learn 0.5.12 to rebuild the results; GROMACS for the simulations. 

## License

GNU Lesser General Public License v2.1; see [LICENSE](LICENSE).
