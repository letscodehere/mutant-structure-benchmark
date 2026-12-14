| Method | Pairs | Global CA RMSD (A) | TM-score | Local RMSD (A) | Mutated side-chain RMSD (A) | chi1 correct | chi1+chi2 correct |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wild type, unchanged (reference) | 49 | 0.35 / 0.37 | 0.994 / 0.990 | 0.67 / 0.67 | - | - | - |
| Naive substitution (PDBFixer) | 49 | 0.35 / 0.37 | 0.994 / 0.990 | 0.70 / 0.77 | 1.32 / 1.50 | 71% [56-85] (n=34) | 39% [21-57] (n=28) |
| FASPR (side-chain packing) | 49 | 0.35 / 0.37 | 0.994 / 0.990 | 0.72 / 0.74 | 0.91 / 1.11 | 79% [65-91] (n=34) | 61% [43-79] (n=28) |
| EvoEF2 (BuildMutant) | 49 | 0.35 / 0.37 | 0.994 / 0.990 | 0.71 / 0.80 | 0.81 / 1.12 | 85% [74-97] (n=34) | 54% [36-71] (n=28) |
| MODELLER (comparative modelling) | 49 | 0.42 / 0.63 | 0.993 / 0.982 | 0.93 / 0.96 | 1.43 / 1.59 | 74% [59-88] (n=34) | 32% [14-50] (n=28) |

Values are median / mean; chi columns give success rate [95% bootstrap CI].
