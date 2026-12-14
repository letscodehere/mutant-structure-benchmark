| Method | Pairs | Global CA RMSD (A) | TM-score | Local RMSD (A) | Mutated side-chain RMSD (A) | chi1 correct | chi1+chi2 correct |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wild type, unchanged (reference) | 95 | 0.35 / 0.46 | 0.993 / 0.988 | 0.61 / 0.70 | - | - | - |
| Naive substitution (PDBFixer) | 95 | 0.35 / 0.46 | 0.993 / 0.988 | 0.61 / 0.72 | 1.13 / 1.51 | 71% [59-81] (n=69) | 53% [40-67] (n=57) |
| FASPR (side-chain packing) | 95 | 0.35 / 0.46 | 0.993 / 0.988 | 0.61 / 0.72 | 0.98 / 1.40 | 72% [61-83] (n=69) | 58% [46-70] (n=57) |
| EvoEF2 (BuildMutant) | 95 | 0.35 / 0.46 | 0.993 / 0.988 | 0.68 / 0.80 | 0.81 / 1.24 | 81% [71-90] (n=69) | 58% [46-70] (n=57) |
| MODELLER (comparative modelling) | 95 | 0.43 / 0.68 | 0.993 / 0.981 | 0.87 / 0.95 | 1.32 / 1.56 | 70% [58-80] (n=69) | 35% [23-47] (n=57) |
| OpenMM energy minimisation | 95 | 0.44 / 0.55 | 0.990 / 0.985 | 0.72 / 0.81 | 1.17 / 1.40 | 72% [62-83] (n=69) | 51% [39-63] (n=57) |
| AlphaFold 3 (AlphaFold Server) | 95 | 0.48 / 0.89 | 0.993 / 0.981 | 0.79 / 1.01 | 0.62 / 1.07 | 87% [78-94] (n=69) | 75% [63-86] (n=57) |
| OpenMM molecular dynamics | 95 | 1.22 / 1.37 | 0.947 / 0.936 | 1.27 / 1.38 | 1.41 / 1.66 | 68% [57-78] (n=69) | 49% [37-61] (n=57) |

Values are median / mean; chi columns give success rate [95% bootstrap CI].
