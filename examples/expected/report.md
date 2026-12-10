# Genomic Window Split Audit

12 windows across 3 splits. The proximity buffer is 10 bp.

| Split | Overlap | Within buffer | Clear | No other split on chromosome |
| --- | ---: | ---: | ---: | ---: |
| test | 1 | 2 | 1 | 0 |
| train | 2 | 2 | 0 | 1 |
| validation | 1 | 2 | 0 | 0 |

| Split pair | Shared unique bases |
| --- | ---: |
| test / train | 35 |
| test / validation | 20 |
| train / validation | 5 |

The audit compares coordinates. Sequence similarity and other forms of leakage require independent checks.
