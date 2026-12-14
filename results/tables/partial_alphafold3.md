| Method | Pairs | Global CA RMSD (A) | TM-score | Local RMSD (A) | Mutated side-chain RMSD (A) | chi1 correct | chi1+chi2 correct |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wild type, unchanged (reference) | 60 | 0.36 / 0.41 | 0.994 / 0.988 | 0.70 / 0.70 | - | - | - |
| Naive substitution (PDBFixer) | 60 | 0.36 / 0.41 | 0.994 / 0.988 | 0.71 / 0.73 | 1.36 / 1.53 | 68% [55-82] (n=44) | 43% [26-60] (n=35) |
| FASPR (side-chain packing) | 60 | 0.36 / 0.41 | 0.994 / 0.988 | 0.71 / 0.73 | 0.93 / 1.24 | 75% [61-89] (n=44) | 63% [46-77] (n=35) |
| EvoEF2 (BuildMutant) | 60 | 0.36 / 0.41 | 0.994 / 0.988 | 0.71 / 0.79 | 0.80 / 1.12 | 84% [73-93] (n=44) | 60% [43-74] (n=35) |
| MODELLER (comparative modelling) | 60 | 0.42 / 0.64 | 0.992 / 0.982 | 0.91 / 0.92 | 1.43 / 1.61 | 70% [57-84] (n=44) | 31% [17-46] (n=35) |
| AlphaFold 3 (AlphaFold Server) | 60 | 0.47 / 1.01 | 0.993 / 0.979 | 0.84 / 1.04 | 0.63 / 1.10 | 89% [80-98] (n=44) | 80% [66-91] (n=35) |

Values are median / mean; chi columns give success rate [95% bootstrap CI].
