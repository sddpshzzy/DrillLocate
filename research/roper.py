"""Rebuild nested Roper River Fe pairs from the operator's CR2011-0704 tables."""

import argparse
import csv
import hashlib
import io
import subprocess
from collections import defaultdict
from decimal import Decimal as D
from itertools import pairwise
from pathlib import Path
from zipfile import ZipFile

URL = "https://geoscience.nt.gov.au/web/bitstreams/5ede6845-4c47-43c3-90f2-1d05cd4279bf/download"
SHA256 = "242056987f9b17b0f74e7b3c3c9291c07de696a027c882047be60a6c893ea6e9"


def load(source):
    if source is None:
        data = subprocess.check_output(
            ["curl", "-fsSL", "--retry", "3", "--max-time", "90", URL]
        )
    else:
        data = source.read_bytes()
    if hashlib.sha256(data).hexdigest() != SHA256:
        raise ValueError("Unexpected Data.zip digest. Check the attachment and its version.")
    with ZipFile(io.BytesIO(data)) as archive:
        if archive.testzip() is not None:
            raise ValueError("ZIP member CRC mismatch")
        output = []
        for name in ("DownholeAssay", "DrillCollars", "DownholeLith"):
            text = archive.read("Data/" + name + ".txt").decode("cp1252")
            rows = [line.split("\t") for line in text.splitlines()]
            meta = {r[0]: r for r in rows if r[0].startswith("H")}
            output.append((meta, [r for r in rows if r[0] == "D"]))
    return output


def reconstruct(source):
    (meta, assays), (_, collars), (_, lith) = load(source)
    if len(assays) != int(meta["H0203"][2]) or len({r[5] for r in assays}) != len(assays):
        raise ValueError("Inconsistent record count or ambiguous sample IDs")
    columns = [i for i, key in enumerate(meta["H1000"]) if key == "Fe"]

    def grade(row):
        # Four identically named Fe fields. Only one field per record has a result.
        (i,) = [col for col in columns if row[col]]
        value = D(row[i]) / {"%": 1, "ppm": 10000}[meta["H1001"][i]]
        if not 0 <= value <= 100:
            raise ValueError("Unusable Fe reading")
        return value, meta["H1002"][i], meta["H1007"][i]

    holes = {r[1]: r[2] for r in collars}
    chips = {(r[1], D(r[2]), D(r[3])): r for r in assays if r[4] == "CHIPS"}
    if len(holes) != len(collars) or len(chips) != sum(r[4] == "CHIPS" for r in assays):
        raise ValueError("Ambiguous collar or single-interval key")
    logs = defaultdict(list)
    for row in lith:
        logs[row[1]].append((D(row[2]), D(row[3]), row[4]))

    for row in assays:
        if row[4] != "COMP":
            continue
        hole, a, b = row[1], D(row[2]), D(row[3])
        matches = []
        for n in range(2, 6):
            step = (b - a) / n
            keys = [(hole, a + i * step, a + (i + 1) * step) for i in range(n)]
            if all(key in chips for key in keys):
                matches.append([chips[key] for key in keys])
        if not matches:
            continue
        (children,) = matches
        if b - a != len(children) or holes[hole] != "RC":
            raise ValueError("Unexpected child support or drilling method")
        if not row[6] or any(not r[6] or r[6] == row[6] for r in children):
            raise ValueError("Parent and child batch separation could not be verified")
        parent, method, lab = grade(row)
        fine = [grade(r) for r in children]
        ((child_method, child_lab),) = {(m, l) for _, m, l in fine}
        values = [x for x, _, _ in fine]
        low, high = min(values), max(values)
        excess = max(D(0), parent - high, low - parent)
        segments = sorted(
            (max(a, left), min(b, right), rock)
            for left, right, rock in logs[hole] if right > a and left < b
        )
        complete = bool(segments) and segments[0][0] == a and segments[-1][1] == b
        complete &= all(u[1] == v[0] for u, v in pairwise(segments))
        rocks = {segment[2] for segment in segments}
        same_lith = complete and len(rocks) == 1 and "" not in rocks
        strict = same_lith and method == child_method and lab == child_lab
        yield {
            "hole": hole, "parent_id": row[5], "from_m": a, "to_m": b,
            "n_fine": len(values), "parent": parent, "fine_min": low, "fine_max": high,
            "fine_mean": sum(values) / len(values),
            "fine_ids": "|".join(r[5] for r in children),
            "fine_values": "|".join(map(str, values)),
            "parent_method": method, "fine_method": child_method,
            "parent_lab": lab, "fine_lab": child_lab,
            "parent_batch": row[6], "fine_batches": "|".join(sorted({r[6] for r in children})),
            "lith_codes": "|".join(sorted(rocks)),
            "same_method": int(method == child_method), "same_lab": int(lab == child_lab),
            "same_lith": int(same_lith), "strict": int(strict),
            "outside": int(excess > 0), "excess_pp": excess,
            "parent_ge_30": int(parent >= 30), "all_fine_lt_30": int(high < 30),
        }


def summary(name, rows):
    return {
        "scope": name, "pairs": len(rows), "holes": len({r["hole"] for r in rows}),
        "fine_count": sum(r["n_fine"] for r in rows),
        "outside": sum(r["outside"] for r in rows),
        "max_excess_pp": max(r["excess_pp"] for r in rows),
        "parent_ge_30": sum(r["parent_ge_30"] for r in rows),
        "parent_ge_30_all_fine_lt_30": sum(r["parent_ge_30"] * r["all_fine_lt_30"] for r in rows),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    pick = parser.add_mutually_exclusive_group(required=True)
    pick.add_argument("--download", action="store_true", help="read the public Data.zip via curl")
    pick.add_argument("--zip", type=Path, help="local CR2011-0704 Data.zip attachment")
    parser.add_argument("--output", type=Path, default=Path("results/roper"))
    args = parser.parse_args()
    pairs = list(reconstruct(args.zip))
    strict = [r for r in pairs if r["strict"]]
    matched = [r for r in pairs if r["same_method"] and r["same_lab"]]
    full, narrow = summary("all", pairs), summary("strict", strict)
    totals = [full, summary("same_method_lab", matched), narrow]
    observed = (full["pairs"], full["holes"], full["fine_count"], full["outside"],
                len(matched), len(strict), narrow["outside"], narrow["max_excess_pp"])
    if observed != (77, 45, 241, 13, 24, 9, 2, D("2.98")):
        raise ValueError(f"Reconstruction mismatch: {observed}")
    args.output.mkdir(exist_ok=True, parents=True)
    for name, rows in (("roper_pairs.csv", pairs), ("roper_summary.csv", totals)):
        with (args.output / name).open("w", encoding="utf-8", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    for row in totals:
        print(row)


if __name__ == "__main__":
    main()
