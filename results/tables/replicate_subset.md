| Method | Pairs | Global CA RMSD (A) | TM-score | Local RMSD (A) | Mutated side-chain RMSD (A) | chi1 correct | chi1+chi2 correct |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wild type, unchanged (reference) | 34 | 0.37 / 0.48 | 0.994 / 0.989 | 0.61 / 0.81 | - | - | - |
| Naive substitution (PDBFixer) | 34 | 0.37 / 0.48 | 0.994 / 0.989 | 0.61 / 0.83 | 1.11 / 1.55 | 77% [58-92] (n=26) | 52% [33-76] (n=21) |
| FASPR (side-chain packing) | 34 | 0.37 / 0.48 | 0.994 / 0.989 | 0.61 / 0.83 | 1.12 / 1.38 | 69% [50-85] (n=26) | 52% [33-71] (n=21) |
| EvoEF2 (BuildMutant) | 34 | 0.37 / 0.48 | 0.994 / 0.989 | 0.65 / 0.86 | 0.81 / 1.20 | 85% [69-96] (n=26) | 62% [38-81] (n=21) |
| MODELLER (comparative modelling) | 34 | 0.54 / 0.66 | 0.992 / 0.986 | 0.83 / 1.05 | 1.43 / 1.75 | 65% [46-85] (n=26) | 29% [10-48] (n=21) |
| OpenMM energy minimisation | 34 | 0.44 / 0.57 | 0.990 / 0.986 | 0.67 / 0.89 | 1.15 / 1.46 | 77% [62-92] (n=26) | 48% [29-71] (n=21) |
| OpenMM molecular dynamics | 34 | 1.12 / 1.35 | 0.951 / 0.943 | 1.42 / 1.50 | 1.62 / 1.86 | 58% [38-73] (n=26) | 29% [10-48] (n=21) |
| AlphaFold 3 (AlphaFold Server) | 34 | 0.47 / 0.68 | 0.993 / 0.986 | 0.82 / 1.06 | 0.87 / 1.22 | 85% [69-96] (n=26) | 76% [57-90] (n=21) |
| Second experimental structure (reference) | 34 | 0.27 / 0.48 | 0.995 / 0.986 | 0.57 / 0.89 | 0.34 / 0.85 | 88% [77-100] (n=26) | 71% [52-90] (n=21) |

Values are median / mean; chi columns give success rate [95% bootstrap CI].
