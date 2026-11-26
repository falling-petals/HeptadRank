**Table 1.**

| Method | Fig. 4e rank ↑ | Fig. 4e hit (%) ↑ | Table S5 rank ↑ | Table S5 hit (%) ↑ |
| --- | ---: | ---: | ---: | ---: |
| Archived iCipa | 94.56 | 84.27 | 94.47 | 85.01 |
| Web iCipa | 94.72 | 85.21 | 94.48 | 85.60 |
| HeptadRank (ours) | **95.98** | **88.03** | 96.09 | 88.73 |
| Web iCipa + kernel | 95.59 | 86.97 | 95.76 | 88.03 |
| HeptadRank + kernel (ours) | 95.85 | **88.03** | **96.11** | **89.44** |

**Table 2.**

| Method | Rank ↑ | Hit (%) ↑ | Mean ρ ↑ |
| --- | ---: | ---: | ---: |
| Potapov | 93.62 | 83.80 | 0.512 |
| bCipa | 92.56 | 82.54 | 0.498 |
| Web iCipa | 94.66 | 86.34 | 0.657 |
| HeptadRank (ours) | **96.14** | **88.38** | **0.666** |

**Table 3.**

| Fold (targets) | Web iCipa | HeptadRank (ours) | Web iCipa + kernel | HeptadRank + kernel (ours) |
| --- | ---: | ---: | ---: | ---: |
| Fold 1 (144) | 70.36 / 35.07 | 71.65 / 38.89 | 72.25 / 38.89 | **74.35** / **40.97** |
| Fold 2 (135) | 69.59 / 41.85 | 70.94 / 44.44 | **74.41** / **48.89** | 73.79 / 48.15 |
| Fold 3 (133) | 69.09 / 35.71 | **74.88** / **43.61** | 71.40 / 42.86 | 72.22 / 42.11 |
| Pooled (412) | 69.70 / 37.50 | 72.46 / 42.23 | 72.68 / 43.45 | **73.48** / **43.69** |

**Table 4.**

| CCmax cohort | Targets | Method | Rank ↑ | Hit (%) ↑ |
| --- | ---: | --- | ---: | ---: |
| Both sequences unseen | 338 | Web iCipa | 94.34 | 85.60 |
| Both sequences unseen | 338 | HeptadRank (ours) | **96.42** | **90.53** |
| Barcode support | 283 | Web iCipa | 93.45 | 84.27 |
| Barcode support | 283 | HeptadRank (ours) | **95.40** | **87.46** |
| Interface distance | 112 | Web iCipa | 92.59 | 78.87 |
| Interface distance | 112 | HeptadRank (ours) | **94.62** | **83.04** |
| Both filters | 106 | Web iCipa | 93.27 | 79.72 |
| Both filters | 106 | HeptadRank (ours) | **94.24** | **82.55** |

**Table 5.**

| Readout | Comparison | Changed | Better / worse / same | Δ rank (points) | Δ hit (pp) |
| --- | --- | ---: | ---: | ---: | ---: |
| Figure 4e | HeptadRank vs archived iCipa | 33 | 24 / 9 / 0 | +1.43 | +3.76 |
| Figure 4e | HeptadRank vs web iCipa | 27 | 18 / 8 / 1 | +1.27 | +2.82 |
| Figure 4e | Kernel added to HeptadRank | 29 | 14 / 15 / 0 | -0.13 | 0.00 |
| Table S5 | HeptadRank vs archived iCipa | 33 | 26 / 7 / 0 | +1.62 | +3.73 |
| Table S5 | HeptadRank vs web iCipa | 27 | 22 / 5 / 0 | +1.61 | +3.13 |
| Table S5 | Kernel added to HeptadRank | 29 | 16 / 13 / 0 | +0.02 | +0.70 |

**Table 6.**

| Method | Rank ↑ | Hit (%) ↑ | Mean ρ ↑ |
| --- | ---: | ---: | ---: |
| Web iCipa | 94.66 | 86.34 | 0.657 |
| iCipa + adjacent | 94.54 | 85.39 | 0.671 |
| iCipa + position + adjacent | 95.69 | 87.68 | **0.674** |
| HeptadRank (ours) | **96.14** | **88.38** | 0.666 |

**Table 7.**

| Method | Full rank ↑ | Full hit (%) ↑ | Backup rank ↑ | Backup hit (%) ↑ |
| --- | ---: | ---: | ---: | ---: |
| Web iCipa | **98.19** | **97.50** | **81.68** | **47.50** |
| HeptadRank (ours) | **98.19** | **97.50** | 72.30 | 42.50 |
| Web iCipa + kernel | 97.36 | 87.50 | 78.37 | 37.50 |
| HeptadRank + kernel (ours) | **98.19** | **97.50** | 78.37 | 37.50 |

**Table 8.**

| Panel | Pool | Web iCipa | HeptadRank (ours) | HeptadRank + kernel (ours) |
| --- | --- | ---: | ---: | ---: |
| CCmax-P | Full | **100.00** / **8 of 8** | **100.00** / **8 of 8** | **100.00** / **8 of 8** |
| CCmax-P | Backup | 82.50 / 5 of 8 | 92.50 / 6 of 8 | **95.00** / **7 of 8** |
| Plaper-CD | Full | **100.00** / **4 of 4** | **100.00** / **4 of 4** | **100.00** / **4 of 4** |
| Plaper-CD | Backup | **100.00** / **4 of 4** | **100.00** / **4 of 4** | **100.00** / **4 of 4** |
| MP3-seq | Expanded | **98.30** / **24 of 24** | **98.30** / **24 of 24** | — |
| MP3-seq | Fig. 2e | **98.61** / **19 of 20** | **98.61** / **19 of 20** | — |
