| Method | Pairs | Global CA RMSD (A) | TM-score | Local RMSD (A) | Mutated side-chain RMSD (A) | chi1 correct | chi1+chi2 correct |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wild type, unchanged (reference) | 34 | 0.37 / 0.48 | 0.994 / 0.989 | 0.61 / 0.81 | - | - | - |
| Naive substitution (PDBFixer) | 34 | 0.37 / 0.48 | 0.994 / 0.989 | 0.66 / 0.90 | 1.11 / 1.55 | 77% [62-92] (n=26) | 52% [33-72] (n=21) |
| FASPR (side-chain packing) | 34 | 0.37 / 0.48 | 0.994 / 0.989 | 0.68 / 0.89 | 1.12 / 1.38 | 69% [50-85] (n=26) | 52% [33-71] (n=21) |
| EvoEF2 (BuildMutant) | 34 | 0.37 / 0.48 | 0.994 / 0.989 | 0.69 / 0.90 | 0.81 / 1.20 | 85% [69-96] (n=26) | 62% [43-81] (n=21) |
| Second experimental structure (reference) | 34 | 0.27 / 0.48 | 0.995 / 0.986 | 0.57 / 0.91 | 0.34 / 0.85 | 88% [77-100] (n=26) | 71% [52-90] (n=21) |

Values are median / mean; chi columns give success rate [95% bootstrap CI].
