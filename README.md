# HPHC: code and data

Code and result files for the article "Provably Short Hypercube Overlays for Resilient Data Gathering in Wireless Sensor Networks" by I. M. Darwish, A. N. Alhejoj, M. H. Almourish, T. Al-Rousan, and L. Mamdouh. The same files are supplied with the article as Supplemental Code S1.

All results come from simulation. The code was written with the help of a generative AI tool, Claude Opus 5.6 (Anthropic), as described in the article.

| File | Purpose |
|---|---|
| `src/hphc.hpp` | Engine and all nine protocols (HPHC, LEACH, HEED, PEGASIS, CBB, CTP-A, MSSO-MST, EEMCR-S, Chuang-HC) |
| `src/sim.cc` | Command-line runs: `steady`, `life`, `fail`, `embed` |
| `src/bound.cc` | Numerical check of the tree-length theorems |
| `check_theorems.py` | Independent check of Theorems 1-4 and computer-assisted proof for Lemma 1 |
| `src/ns3_check.cc` | Packet-level cross-check in ns-3.41 (IEEE 802.15.4) |
| `src/length.cc` | Tree length of HPHC and of the hypercube of Chuang et al. on the same layouts |
| `check_chuang.py` | Second transcription of the algorithm of Chuang et al., compared with `src/hphc.hpp` on 60 layouts |
| `src/dump.cc` | Writes one deployment for Figure 1 |
| `run_all.sh`, `run_ns3.sh` | Regenerate every result file in `results/` |
| `analyse.py`, `figures.py` | Tables, paired tests, and Figures 1-9 |

Build with `make` (g++ with C++17; ns-3.41 is needed only for `ns3_check`; use `make sim dump bound length` without it).
Python 3 needs numpy, pandas, scipy, matplotlib, and Pillow.

Order: `make`, `./run_all.sh`, `./run_ns3.sh`, `python3 analyse.py`, `python3 figures.py`.
Seeds 1-30 are the evaluation deployments. Seeds 9001-9010 were used only to choose settings.

Notes on three baselines
* MSSO-MST minimises the published head and relay objectives (Yang et al., Sci Rep 2024) by swap search with 900 evaluations, not by the snake optimizer.
* EEMCR-S replaces the mobile collectors of Prince et al. (Sci Rep 2025) with cell-by-cell forwarding to a static sink.
* Chuang-HC follows the published construction (Chuang et al., J Inf Sci Eng 2007, Section 3). Links use the common multi-hop transport, and rebuilding and label replacement cost no messages.
* Area failures: `./sim fail <protocol> 256 1000 <seed> f=0.3 area=1` fails the 30% of nodes nearest to a random point (tags `area` and `arearec` in the result files). In deployment 11 no survivor can reach the sink, and `analyse.py` leaves it out of the area comparisons.
