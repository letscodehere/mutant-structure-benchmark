| Method | Pairs | Global CA RMSD (A) | TM-score | Local RMSD (A) | Mutated side-chain RMSD (A) | chi1 correct | chi1+chi2 correct |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wild type, unchanged (reference) | 1 | 0.80 / 0.80 | 0.959 / 0.959 | 1.65 / 1.65 | - | - | - |
| Naive substitution (PDBFixer) | 1 | 0.80 / 0.80 | 0.959 / 0.959 | 1.65 / 1.65 | 5.93 / 5.93 | 0% [0-0] (n=1) | 0% [0-0] (n=1) |
| FASPR (side-chain packing) | 1 | 0.80 / 0.80 | 0.959 / 0.959 | 1.65 / 1.65 | 6.82 / 6.82 | 0% [0-0] (n=1) | 0% [0-0] (n=1) |
| EvoEF2 (BuildMutant) | 1 | 0.80 / 0.80 | 0.959 / 0.959 | 1.77 / 1.77 | 6.78 / 6.78 | 0% [0-0] (n=1) | 0% [0-0] (n=1) |
| MODELLER (comparative modelling) | 1 | 0.91 / 0.91 | 0.960 / 0.960 | 1.87 / 1.87 | 2.78 / 2.78 | 100% [100-100] (n=1) | 100% [100-100] (n=1) |
| AlphaFold 3 (AlphaFold Server) | 1 | 0.39 / 0.39 | 0.990 / 0.990 | 0.63 / 0.63 | 0.48 / 0.48 | 100% [100-100] (n=1) | 100% [100-100] (n=1) |

Values are median / mean; chi columns give success rate [95% bootstrap CI].
