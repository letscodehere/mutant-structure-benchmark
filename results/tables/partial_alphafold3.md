| Method | Pairs | Global CA RMSD (A) | TM-score | Local RMSD (A) | Mutated side-chain RMSD (A) | chi1 correct | chi1+chi2 correct |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wild type, unchanged (reference) | 20 | 0.35 / 0.36 | 0.994 / 0.991 | 0.71 / 0.66 | - | - | - |
| Naive substitution (PDBFixer) | 20 | 0.35 / 0.36 | 0.994 / 0.991 | 0.71 / 0.66 | 1.46 / 1.60 | 80% [60-100] (n=15) | 31% [8-54] (n=13) |
| FASPR (side-chain packing) | 20 | 0.35 / 0.36 | 0.994 / 0.991 | 0.71 / 0.66 | 1.31 / 1.21 | 87% [67-100] (n=15) | 62% [38-85] (n=13) |
| EvoEF2 (BuildMutant) | 20 | 0.35 / 0.36 | 0.994 / 0.991 | 0.71 / 0.71 | 1.33 / 1.17 | 87% [67-100] (n=15) | 38% [15-62] (n=13) |
| MODELLER (comparative modelling) | 20 | 0.40 / 0.64 | 0.993 / 0.973 | 0.92 / 0.90 | 1.16 / 1.44 | 93% [80-100] (n=15) | 38% [15-62] (n=13) |
| AlphaFold 3 (AlphaFold Server) | 20 | 0.43 / 1.39 | 0.994 / 0.970 | 0.80 / 1.06 | 0.86 / 1.05 | 100% [100-100] (n=15) | 77% [54-100] (n=13) |

Values are median / mean; chi columns give success rate [95% bootstrap CI].
