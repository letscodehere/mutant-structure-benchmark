| Method | Pairs | Global CA RMSD (A) | TM-score | Local RMSD (A) | Mutated side-chain RMSD (A) | chi1 correct | chi1+chi2 correct |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wild type, unchanged (reference) | 40 | 0.36 / 0.37 | 0.994 / 0.990 | 0.69 / 0.68 | - | - | - |
| Naive substitution (PDBFixer) | 40 | 0.36 / 0.37 | 0.994 / 0.990 | 0.69 / 0.72 | 1.23 / 1.53 | 69% [50-85] (n=26) | 33% [14-52] (n=21) |
| FASPR (side-chain packing) | 40 | 0.36 / 0.37 | 0.994 / 0.990 | 0.69 / 0.71 | 0.91 / 1.14 | 81% [65-96] (n=26) | 62% [43-81] (n=21) |
| EvoEF2 (BuildMutant) | 40 | 0.36 / 0.37 | 0.994 / 0.990 | 0.69 / 0.78 | 0.82 / 1.12 | 88% [73-100] (n=26) | 48% [29-71] (n=21) |
| MODELLER (comparative modelling) | 40 | 0.42 / 0.61 | 0.993 / 0.981 | 0.90 / 0.92 | 1.20 / 1.56 | 77% [58-92] (n=26) | 24% [5-43] (n=21) |
| AlphaFold 3 (AlphaFold Server) | 40 | 0.43 / 1.00 | 0.993 / 0.978 | 0.84 / 1.02 | 0.61 / 1.06 | 92% [81-100] (n=26) | 71% [52-90] (n=21) |

Values are median / mean; chi columns give success rate [95% bootstrap CI].
