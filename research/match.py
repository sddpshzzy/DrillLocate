"""Match by support before using assays. Depth endpoints must agree exactly on a 1e-6 m integer grid."""

import csv
import itertools
import os
import zipfile
from collections import Counter, defaultdict
from decimal import Decimal as F
from functools import lru_cache

import numpy as np
import pandas as pd
from nt_download import D, P, store_table


def scalar(v):
    try:
        z = F(v)
        return z if z.is_finite() else None
    except Exception:
        return None


@lru_cache(maxsize=100000)
def depth(v):
    val = scalar(v)
    if val is None or val < 0 or val > 15000:
        return -1
    u = val * 1000000
    return int(u) if u == int(u) else -1


def val(row, el):
    txt = row[18].strip()
    num = scalar(row[16])
    x = scalar(txt.lstrip("<").strip())
    unit = row[17].strip().upper()
    m = {"PPM": 1, "PCT": 10000, "PPB": 0.001}.get(unit)
    if m is None or x is None or x < 0 or num is None:
        return
    if txt.startswith("<") and abs(num) == x:
        lo = 0.0
    elif num == x and num >= 0:
        lo = float(num)
    else:
        return
    scale = m / (1 if el == "AU" else 1e4)
    cap = 1e6 if el == "AU" else 100
    if x > F("1e9") or float(x) * scale > cap:
        return
    return lo * scale, float(x) * scale


def reports(fn):
    with open(P / (fn + ".csv"), newline="") as f:
        rd = csv.reader(f)
        next(rd)
        for ar, group in itertools.groupby(rd, lambda r: r[0]):
            samples = defaultdict(list)
            for row in group:
                a, b = map(depth, row[7:9])
                el = row[15].strip().upper()
                h = row[5].strip()
                if not h or a < 0 or b <= a:
                    continue
                if el in ["FE", "AU", "CU"]:
                    samples[el, h].append((a, b, row))
            yield ar, samples


def lookup(fn="raw"):
    counter = Counter()
    good = []
    tab = []
    for ar, by in reports(fn):
        for (el, h), group in by.items():
            counter[el, "rows"] += len(group)
            if len(group) == 1:
                continue
            # Require complete equidistant cover by exactly k=2..5 subintervals.
            pos = defaultdict(list)
            for l, r, s in group:
                pos[l, r].append(s)
            if len({l for l, r in pos}) == len(pos):
                continue
            starts = defaultdict(list)
            for a, b in pos:
                starts[a].append(b)
            for l, r in pos:
                if len(starts[l]) < 2:
                    continue
                matches = []
                for k in [2, 3, 4, 5]:
                    if (r - l) % k:
                        continue
                    step = (r - l) // k
                    keys = [(l + i * step, l + (i + 1) * step) for i in range(k)]
                    if all(y in pos for y in keys):
                        matches.append(keys)
                if not matches:
                    continue
                counter[el, "geometry"] += 1
                if len(matches) > 1:
                    continue
                keys = matches[0]

                # Even a second *unequal* tiling disqualifies the parent.
                @lru_cache(None)
                def paths(x):
                    if x == r:
                        return 1
                    return min(
                        2,
                        sum(
                            paths(y)
                            for y in starts.get(x, [])
                            if y <= r and (x, y) != (l, r)
                        ),
                    )

                if paths(l) != 1:
                    continue
                counter[el, "sole_tiling"] += 1
                keys = [(l, r)] + keys
                if any(len(pos[y]) != 1 for y in keys):
                    continue
                group0 = [pos[y][0] for y in keys]
                ids = [s[1].strip().upper() for s in group0]
                refs = [s[2].strip().upper() for s in group0]
                if (
                    "" in ids
                    or len(set(ids)) != len(ids)
                    or len(set(s[6].strip() for s in group0)) != 1
                ):
                    continue
                counter[el, "distinct_id"] += 1
                unique_refs = int("" not in refs and len(set(refs)) == len(refs))
                if not unique_refs:
                    continue
                counter[el, "distinct_ref"] += 1
                v = [val(s, el) for s in group0]
                if any(x is None for x in v):
                    continue
                counter[el, "numeric"] += 1
                same = lambda i: int(
                    len(set(x[i].strip().upper() for x in group0)) == 1
                )
                known = lambda i: all(
                    s[i].strip().upper()
                    not in ("", "NA", "N/A", "UNK", "UNKNOWN", "NR")
                    for s in group0
                )
                jobgood = all(("CR" not in s[11]) and known(11) for s in group0)
                d = dict(
                    ar=ar,
                    h=h,
                    hname=group0[0][6],
                    el=el,
                    a=l / 1e6,
                    b=r / 1e6,
                    k=len(v) - 1,
                    one_m=int(r - l == (len(v) - 1) * 1000000),
                    assay=group0[0][13],
                    lab=group0[0][12],
                    sample_type=group0[0][4],
                    same_method=same(13),
                    same_lab=same(12),
                    documented=int(same(13) and same(12) and known(13) and known(12)),
                    same_prep=same(4),
                    jobs_separate=int(
                        jobgood and group0[0][11] not in {s[11] for s in group0[1:]}
                    ),
                    ids="|".join(ids),
                    refs="|".join(refs),
                    p=v[0][0],
                    ph=v[0][1],
                    lo=[x[0] for x in v[1:]],
                    hi=[x[1] for x in v[1:]],
                )
                good.append(d)
    u = pd.DataFrame(good).sort_values(["el", "h", "a", "b"]).reset_index(drop=True)
    o = (
        (u.h == u.h.shift())
        & (u.el == u.el.shift())
        & (u.a < u.groupby(["el", "h"]).b.cummax().shift())
    )
    o |= (u.h == u.h.shift(-1)) & (u.el == u.el.shift(-1)) & (u.b > u.a.shift(-1))
    u = u[~o].copy()
    counts = u.el.value_counts()
    with zipfile.ZipFile(os.environ.get("DRILL_SOURCE", P / "nt-sparse.zip")) as z:
        c = pd.read_csv(
            z.open("NTGS-DIP001/02_CSV_Files/NT_DrillholeCollars.csv"),
            dtype=str,
            encoding="utf-8-sig",
            keep_default_na=False,
        )
    c = c[~c.DrillholeId.duplicated(keep=False)]
    u = u.merge(
        c[["DrillholeId", "HoleRef", "TotalDepth", "DrillMethod", "ReportID"]],
        left_on="h",
        right_on="DrillholeId",
        how="left",
        validate="many_to_one",
    )
    u = u[
        (u.HoleRef == u.hname) & (u.b <= pd.to_numeric(u.TotalDepth, errors="coerce"))
    ].copy()
    for el, w in u.groupby("el"):
        row = {
            "el": el,
            **{k: count for (e, k), count in counter.items() if e == el},
            "disjoint": counts[el],
            "depth_checked": len(w),
            "reports": w.ar.nunique(),
            "holes": w.h.nunique(),
            "known_method_and_lab": w.documented.sum(),
            "one_m": w.one_m.sum(),
            "jobs_separate": w.jobs_separate.sum(),
        }
        tab.append(row)
    u["one_low"] = u.lo.map(max)
    u["one_high"] = u.hi.map(max)
    u["mean_low"] = u.lo.map(np.mean)
    u["mean_high"] = u.hi.map(np.mean)
    u["pt"] = (u.ph == u.p) & (u.mean_low == u.mean_high)
    store_table(u, fn + "_match.json")
    print(pd.DataFrame(tab).to_string(index=False))
    if fn == "raw":
        pd.DataFrame(tab).to_csv(D / "screen.csv", index=False)
    return u


if __name__ == "__main__":
    import sys

    x = lookup(*sys.argv[1:])
    print(x.groupby(["ar", "el"]).size().nlargest(8))
