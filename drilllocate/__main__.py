"""Read coarse assays from one hole, test a fixed list and request the next batch."""

import argparse
import csv
import json
from pathlib import Path

from . import Sample, Task, joint_value


def samples(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        table = csv.DictReader(f)
        fields = ["sample_id", "from_m", "to_m", "grade"]
        if table.fieldnames not in (fields, fields + ["cost"]):
            raise ValueError("CSV header must be sample_id,from_m,to_m,grade[,cost]")
        for line, row in enumerate(table, 2):
            if None in row or None in row.values():
                raise ValueError(f"wrong number of fields at line {line}")
            yield Sample(**row)


def readings(path):
    def unique(items):
        if len(dict(items)) != len(items):
            raise ValueError("duplicate sample ID in readings")
        return dict(items)

    supplied = json.loads(
        path.read_text(encoding="utf-8"), parse_float=str, object_pairs_hook=unique
    )
    if not isinstance(supplied, dict) or any(
        not isinstance(v, list) for v in supplied.values()
    ):
        raise ValueError("readings must map sample IDs to arrays of fragment grades")
    return supplied


def main():
    p = argparse.ArgumentParser(prog="drilllocate", description=__doc__)
    p.add_argument("coarse", type=Path, help="single-hole CSV")
    p.add_argument("--start", required=True, help="first window start, m")
    p.add_argument("--length", required=True, help="common window length, m")
    p.add_argument("--count", required=True, type=int, help="number of windows")
    p.add_argument("--threshold", required=True, help="minimum acceptable window mean")
    p.add_argument("--cap", required=True, help="pointwise upper grade bound")
    p.add_argument(
        "--delta-pct",
        default="0",
        help="relative half-width of the coarse grade, percent",
    )
    p.add_argument("--policy", choices=("median", "static", "two"), default="median")
    p.add_argument("--readings", type=Path, help="JSON of completed exact batches")
    p.add_argument(
        "--eta", help="LP only, absolute fragment reading half-width in grade units"
    )
    p.add_argument(
        "--rational", action="store_true", help="emit exact fractions as strings"
    )
    args = p.parse_args()
    if args.eta is not None and args.readings:
        p.error(
            "the LP is an ex ante calculation and cannot condition on supplied readings"
        )
    try:
        task = Task(
            samples(args.coarse),
            start=args.start,
            length=args.length,
            count=args.count,
            threshold=args.threshold,
            cap=args.cap,
            delta_pct=args.delta_pct,
        )
        result = {"exact_reading_plan": task.plan()}
        if args.eta is None:
            result["decision"] = task.advance(
                readings(args.readings) if args.readings else None, args.policy
            )
        else:
            value = joint_value(task, args.eta)
            threshold = float(task.threshold)
            near = abs(value - threshold) <= 1e-8 * max(1, abs(threshold))
            result["all_internal_lp"] = dict(
                value=value,
                near_threshold=near,
                verdict="review"
                if near
                else ("passes" if value > threshold else "fails"),
            )
        print(json.dumps(result, indent=2, default=str if args.rational else float))
    except (OSError, ValueError, ImportError, RuntimeError, csv.Error) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
