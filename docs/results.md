# Recognition results

Each method tested the same inputs. A candidate passed the invariant
checks. Confirmation requires a fit within the error limit at every vertex.

| Family | Known status | Method | Cases | Confirmed | Candidate | Inconclusive | Rejected |
|---|---|---|---:|---:|---:|---:|---:|
| `regular` | compatible | geometric | 256 | 160 | 0 | 96 | 0 |
| `regular` | compatible | invariants | 256 | 0 | 256 | 0 | 0 |
| `regular` | compatible | combined | 256 | 256 | 0 | 0 | 0 |
| `close_pair` | incompatible | geometric | 128 | 0 | 0 | 0 | 128 |
| `close_pair` | incompatible | invariants | 128 | 0 | 32 | 0 | 96 |
| `close_pair` | incompatible | combined | 128 | 0 | 0 | 0 | 128 |
| `rectangle` | incompatible | geometric | 16 | 0 | 0 | 0 | 16 |
| `rectangle` | incompatible | invariants | 16 | 0 | 16 | 0 | 0 |
| `rectangle` | incompatible | combined | 16 | 0 | 0 | 0 | 16 |
| `boundary` | compatible | geometric | 128 | 32 | 0 | 96 | 0 |
| `boundary` | compatible | invariants | 128 | 0 | 128 | 0 | 0 |
| `boundary` | compatible | combined | 128 | 121 | 0 | 7 | 0 |

![Confirmed regular polygons by relative error limit](results.svg)

[Counts by size and error limit](results.csv)
