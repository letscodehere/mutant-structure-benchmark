| Method | Pairs | Global CA RMSD (A) | TM-score | Local RMSD (A) | Mutated side-chain RMSD (A) | chi1 correct | chi1+chi2 correct |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wild type, unchanged (reference) | 80 | 0.35 / 0.43 | 0.993 / 0.988 | 0.61 / 0.68 | - | - | - |
| Naive substitution (PDBFixer) | 80 | 0.35 / 0.43 | 0.993 / 0.988 | 0.61 / 0.70 | 1.13 / 1.48 | 68% [55-80] (n=56) | 47% [31-60] (n=45) |
| FASPR (side-chain packing) | 80 | 0.35 / 0.43 | 0.993 / 0.988 | 0.61 / 0.70 | 0.93 / 1.33 | 73% [61-84] (n=56) | 60% [44-73] (n=45) |
| EvoEF2 (BuildMutant) | 80 | 0.35 / 0.43 | 0.993 / 0.988 | 0.67 / 0.78 | 0.72 / 1.18 | 80% [70-91] (n=56) | 60% [47-76] (n=45) |
| MODELLER (comparative modelling) | 80 | 0.45 / 0.62 | 0.992 / 0.984 | 0.85 / 0.90 | 1.24 / 1.52 | 73% [61-84] (n=56) | 33% [20-47] (n=45) |
| AlphaFold 3 (AlphaFold Server) | 80 | 0.48 / 0.89 | 0.993 / 0.982 | 0.81 / 0.98 | 0.61 / 1.00 | 89% [80-96] (n=56) | 80% [69-91] (n=45) |

Values are median / mean; chi columns give success rate [95% bootstrap CI].
