| Method | Pairs | Global CA RMSD (A) | TM-score | Local RMSD (A) | Mutated side-chain RMSD (A) | chi1 correct | chi1+chi2 correct |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wild type, unchanged (reference) | 100 | 0.35 / 0.46 | 0.993 / 0.988 | 0.61 / 0.70 | - | - | - |
| Naive substitution (PDBFixer) | 100 | 0.35 / 0.46 | 0.993 / 0.988 | 0.61 / 0.72 | 1.12 / 1.47 | 71% [60-81] (n=72) | 53% [41-66] (n=59) |
| FASPR (side-chain packing) | 100 | 0.35 / 0.46 | 0.993 / 0.988 | 0.61 / 0.72 | 0.95 / 1.35 | 74% [64-83] (n=72) | 59% [47-71] (n=59) |
| EvoEF2 (BuildMutant) | 100 | 0.35 / 0.46 | 0.993 / 0.988 | 0.67 / 0.80 | 0.80 / 1.20 | 82% [74-90] (n=72) | 59% [47-71] (n=59) |
| MODELLER (comparative modelling) | 100 | 0.45 / 0.68 | 0.992 / 0.981 | 0.87 / 0.94 | 1.27 / 1.54 | 71% [60-81] (n=72) | 36% [24-47] (n=59) |
| OpenMM energy minimisation | 100 | 0.44 / 0.56 | 0.990 / 0.985 | 0.71 / 0.82 | 1.12 / 1.37 | 72% [61-83] (n=72) | 51% [37-63] (n=59) |
| OpenMM molecular dynamics | 100 | 1.23 / 1.38 | 0.947 / 0.936 | 1.29 / 1.40 | 1.41 / 1.70 | 68% [57-79] (n=72) | 49% [36-63] (n=59) |
| AlphaFold 3 (AlphaFold Server) | 100 | 0.48 / 0.88 | 0.992 / 0.981 | 0.79 / 1.00 | 0.61 / 1.03 | 88% [79-94] (n=72) | 76% [66-86] (n=59) |

Values are median / mean; chi columns give success rate [95% bootstrap CI].
