| Method | Pairs | Global CA RMSD (A) | TM-score | Local RMSD (A) | Mutated side-chain RMSD (A) | chi1 correct | chi1+chi2 correct |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wild type, unchanged (reference) | 55 | 0.38 / 0.46 | 0.993 / 0.987 | 0.64 / 0.70 | - | - | - |
| Naive substitution (PDBFixer) | 55 | 0.38 / 0.46 | 0.993 / 0.987 | 0.64 / 0.73 | 1.05 / 1.51 | 69% [56-83] (n=36) | 47% [30-67] (n=30) |
| FASPR (side-chain packing) | 55 | 0.38 / 0.46 | 0.993 / 0.987 | 0.64 / 0.73 | 0.86 / 1.31 | 67% [50-81] (n=36) | 60% [43-77] (n=30) |
| EvoEF2 (BuildMutant) | 55 | 0.38 / 0.46 | 0.993 / 0.987 | 0.70 / 0.80 | 0.67 / 1.17 | 81% [67-92] (n=36) | 60% [43-77] (n=30) |
| MODELLER (comparative modelling) | 55 | 0.49 / 0.77 | 0.991 / 0.976 | 0.86 / 0.97 | 1.43 / 1.73 | 64% [47-81] (n=36) | 30% [13-47] (n=30) |
| OpenMM energy minimisation | 55 | 0.46 / 0.56 | 0.990 / 0.985 | 0.72 / 0.82 | 1.00 / 1.40 | 75% [61-89] (n=36) | 50% [33-67] (n=30) |
| AlphaFold 3 (AlphaFold Server) | 55 | 0.48 / 0.93 | 0.992 / 0.980 | 0.75 / 0.99 | 0.62 / 1.17 | 86% [75-97] (n=36) | 73% [57-87] (n=30) |
| OpenMM molecular dynamics | 55 | 1.25 / 1.44 | 0.946 / 0.930 | 1.31 / 1.43 | 1.30 / 1.67 | 67% [50-81] (n=36) | 53% [33-70] (n=30) |

Values are median / mean; chi columns give success rate [95% bootstrap CI].
