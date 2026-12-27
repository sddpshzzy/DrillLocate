"""Check whether the first split can share a total with its parent.

Run after reproduce.py. No data download or data release occurs here.
Usage: python research/compatibility.py results
"""
import argparse
from pathlib import Path
import pandas as pd


def evaluate(directory, dataset):
    tasks = pd.read_csv(directory / (dataset + ".csv"), dtype={"h": str})
    pairs = pd.read_csv(directory / "pair_index.csv", dtype={"id": str})
    eligible = tasks[(tasks.scope == "all") & (tasks.K > 1) & (tasks.L == 5)].copy()
    eligible["task_id"] = eligible.index
    pairs["ref"] = pairs.refs.str.split("|", regex=False).str[0]
    eligible["ref"] = eligible.seq_query.str.split("|", regex=False).str[0]
    z = eligible.merge(pairs, on=["ar", "element", "ref"], how="left", suffixes=("", "_pair"))
    x = z[(z.h == z.id) & (z.a < z.depth + z.position + 5 * z.K) &
          (z.b > z.depth + z.position)].copy()
    assert len(x) == len(eligible) == x.task_id.nunique()
    x["gap"] = ((x.coarse - x.mean_upper).clip(lower=0) +
                (x.mean_lower - x.coarse_upper).clip(lower=0))
    x["incompatible"] = x.gap > 1e-8
    unique = x.drop_duplicates(["ar", "element", "id", "ref", "a", "b"]).copy()
    unique["above_tenth"] = unique.gap > 0.1 * unique["T"] + 1e-8
    print(dataset, "incompatible tasks", int(x.incompatible.sum()), "of", len(x))
    print("Unique first parent-element pairs:", len(unique), "in", unique.ar.nunique(), "reports")
    print(unique.groupby("element").agg(n=("gap", "size"), median=("gap", "median"),
          gap_over_10pct_of_cutoff=("above_tenth", "sum")))
    unique.to_csv(directory / (dataset + "_first_split.csv"), index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    for name in ("chain_tasks", "shift_tasks"):
        evaluate(args.directory, name)
