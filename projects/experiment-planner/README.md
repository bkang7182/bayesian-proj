# Corrosion experiment planner

**Status: early prototype.** The first milestone counts published cases at each oxygen, peroxide, and hydrogen setting. Cases sharing a gas mixture can differ in conductivity or corrosion potential, so the counts do not measure experimental replication.

Run `python projects/experiment-planner/coverage.py` from the repository root. It reads the existing `data.csv` and prints one CSV row per gas mixture.

## Which cases can I compare?

| Oxygen (ppb) | Peroxide (ppb) | Hydrogen (ppb) | Case IDs | Conductivity (µS/cm) |
| ---: | ---: | ---: | --- | --- |
| 50 | 20 | 50 | 1, 2 | 0.1, 0.3 |
| 100 | 50 | 50 | 3 | 0.1 |
| 200 | 100 | 20 | 4, 5, 6 | 0.1, 0.3 |
| 240 | 570 | 14 | 7 | 0.3 |
| 440 | 150 | 50 | 8, 9 | 0.1, 0.3 |

Cases 5 and 6 share all three gas concentrations and a conductivity of 0.3 µS/cm. Their reported corrosion potentials differ. Use the case IDs to check those values in [the source data](../../data.csv) before interpreting the difference in crack growth rates.

## Open milestone

Define a criterion for choosing the next experiment and compare it against a baseline. Candidate ranking is still unimplemented.
