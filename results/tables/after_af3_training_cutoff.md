| Method | Pairs | Global CA RMSD (A) | TM-score | Local RMSD (A) | Mutated side-chain RMSD (A) | chi1 correct | chi1+chi2 correct |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wild type, unchanged (reference) | 13 | 0.39 / 0.71 | 0.995 / 0.980 | 0.57 / 0.78 | - | - | - |
| Naive substitution (PDBFixer) | 13 | 0.39 / 0.71 | 0.995 / 0.980 | 0.57 / 0.81 | 1.11 / 1.48 | 70% [40-90] (n=10) | 56% [22-89] (n=9) |
| FASPR (side-chain packing) | 13 | 0.39 / 0.71 | 0.995 / 0.980 | 0.57 / 0.81 | 0.90 / 1.46 | 70% [40-100] (n=10) | 56% [22-89] (n=9) |
| EvoEF2 (BuildMutant) | 13 | 0.39 / 0.71 | 0.995 / 0.980 | 0.62 / 0.88 | 0.56 / 1.43 | 70% [40-90] (n=10) | 56% [22-89] (n=9) |
| MODELLER (comparative modelling) | 13 | 0.91 / 1.18 | 0.981 / 0.959 | 0.95 / 1.14 | 1.32 / 1.40 | 60% [30-90] (n=10) | 56% [22-89] (n=9) |
| OpenMM energy minimisation | 13 | 0.46 / 0.79 | 0.990 / 0.977 | 0.63 / 0.88 | 1.01 / 1.46 | 70% [40-90] (n=10) | 67% [33-100] (n=9) |
| OpenMM molecular dynamics | 13 | 1.29 / 1.62 | 0.937 / 0.927 | 1.32 / 1.37 | 1.22 / 1.87 | 60% [30-90] (n=10) | 56% [22-89] (n=9) |
| AlphaFold 3 (AlphaFold Server) | 13 | 0.67 / 0.98 | 0.989 / 0.975 | 0.74 / 1.08 | 0.62 / 1.00 | 70% [40-100] (n=10) | 56% [22-89] (n=9) |

Values are median / mean; chi columns give success rate [95% bootstrap CI].
