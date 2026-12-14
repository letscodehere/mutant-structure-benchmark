| Method | Pairs | Global CA RMSD (A) | TM-score | Local RMSD (A) | Mutated side-chain RMSD (A) | chi1 correct | chi1+chi2 correct |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wild type, unchanged (reference) | 100 | 0.35 / 0.46 | 0.993 / 0.988 | 0.61 / 0.70 | - | - | - |
| Naive substitution (PDBFixer) | 100 | 0.35 / 0.46 | 0.993 / 0.988 | 0.66 / 0.78 | 1.12 / 1.47 | 71% [60-81] (n=72) | 53% [41-66] (n=59) |
| FASPR (side-chain packing) | 100 | 0.35 / 0.46 | 0.993 / 0.988 | 0.66 / 0.78 | 0.95 / 1.35 | 74% [64-83] (n=72) | 59% [47-71] (n=59) |
| EvoEF2 (BuildMutant) | 100 | 0.35 / 0.46 | 0.993 / 0.988 | 0.70 / 0.83 | 0.80 / 1.20 | 82% [74-90] (n=72) | 59% [47-71] (n=59) |

Values are median / mean; chi columns give success rate [95% bootstrap CI].
