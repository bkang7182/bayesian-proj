"""Summarize the published gas mixtures available for experiment planning."""
import csv
from collections import Counter
from pathlib import Path


def main():
    data = Path(__file__).resolve().parents[2] / "data.csv"
    with data.open(newline="") as source:
        fields = ("O2_ppb", "H2O2_ppb", "H2_ppb")
        counts = Counter(tuple(int(row[key]) for key in fields)
                         for row in csv.DictReader(source))
    print("O2_ppb,H2O2_ppb,H2_ppb,cases")
    for mixture, count in sorted(counts.items()):
        print(*mixture, count, sep=",")


if __name__ == "__main__":
    main()
