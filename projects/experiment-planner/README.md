# Corrosion experiment planner

**Status: early prototype.** The first milestone counts published cases at each oxygen, peroxide, and hydrogen setting. Cases sharing a gas mixture can differ in conductivity or corrosion potential, so the counts do not measure experimental replication.

Run `python projects/experiment-planner/coverage.py` from the repository root. It reads the existing `data.csv` and prints one CSV row per gas mixture.

## Open milestone

Define a criterion for choosing the next experiment and compare it against a baseline. Candidate ranking is still unimplemented.
