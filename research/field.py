"""Re-read historical drillhole table attachments and classify the raw, equal-support comparisons."""

import hashlib
import os
import re
import subprocess
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from nt_download import D, P, read_table, store_table

refs = {
    "CR2004-0146": (
        "728769ab-7460-4e50-a6af-292dfbc986d0",
        "df90bc0ba40bf822b3b91900104fe53a2681ad20732152e96989471b1014eade",
    ),
    "CR2007-0294": (
        "406a4092-596c-4995-9f5e-6d4c68b9e35a",
        "f089bc95d89e06db5d03fba21f023d0e55f805a5c3b97010b56425ad54a9d2a6",
    ),
    "CR2006-0326": (
        "aef3d7fd-cfab-4ec6-8d54-da42e28f0191",
        "c104726cd1746eedd99ac486e2f79497248c770b139941bfbf1c180d16e3a5d0",
    ),
}


def original(ar):
    x, h = refs[ar]
    p = Path(os.environ.get("DRILL_ATTACHMENTS", P)) / (ar + "-append.bin")
    if "DRILL_ATTACHMENTS" in os.environ and not p.is_file():
        raise FileNotFoundError(p)
    if not p.exists():
        subprocess.run(
            [
                "curl",
                "-fsSL",
                "--retry",
                "3",
                "https://geoscience.nt.gov.au/web/bitstreams/" + x + "/download",
                "-o",
                str(p),
            ],
            check=True,
        )
    assert hashlib.sha256(p.read_bytes()).hexdigest() == h
    with zipfile.ZipFile(p) as f:
        read = lambda u: (
            f.read(next(v for v in f.namelist() if u in v))
            .decode("latin1")
            .splitlines()
        )
        rows = read("SAMP")
        if ar == "CR2006-0326":
            q = [s.split("\t") for s in rows if s.startswith("D\t")]
            a = [s.split("\t") for s in read("ASSAY") if s.startswith("D\t")]
            g = {s[1]: s for s in a if s[4].upper() == "AU" and s[5] == "0"}
            info = []
            for s in q:
                if s[5] not in g:
                    continue
                z = g[s[5]]
                y = z[9]
                try:
                    v = float(y) * ({"ppb": 0.001, "ppm": 1.0}[z[8].lower()])
                except (KeyError, ValueError):
                    continue
                info.append([s[2], s[5], s[3], s[4], z[12], z[7], s[7], v])
            x = pd.DataFrame(
                info,
                columns=[
                    "HOLE_ID",
                    "SAMPNO",
                    "DEPTHFROM",
                    "DEPTHTO",
                    "SUBMCODE",
                    "METHOD",
                    "RESPLIT",
                    "AU_PPM",
                ],
            )
        else:
            c = int(rows[1].split()[0])
            a = [
                (y[:10].strip().replace(" ", ""), int(y.split()[-2]))
                for y in rows[2 : 2 + c]
            ]
            k = np.cumsum([0] + [y[1] for y in a])
            x = pd.DataFrame(
                [[s[i:j].strip() for i, j in zip(k, k[1:])] for s in rows[2 + c :]],
                columns=[y[0] for y in a],
            )
    x["a"] = pd.to_numeric(x.DEPTHFROM, errors="coerce")
    x["b"] = pd.to_numeric(x.DEPTHTO, errors="coerce")
    x["lab_code"] = x.SUBMCODE.str.strip()
    return x[x.a.notna() & x.b.notna()].copy()


def flag(r, m):
    if r.ar not in refs:
        return {}
    cat = r.ar == "CR2004-0146"
    staff = r.ar == "CR2006-0326"
    if staff and r.el != "AU":
        return {}
    if not staff and not re.fullmatch(
        "CWRC02[1-9]" if cat else "MARC0(09|[12][0-9]|3[0-4])", r.hname
    ):
        return {}
    step = (r.b - r.a) / r.k
    if step != 1 or r.k != (4 if staff else 3):
        return {}
    head = r.refs.split("|")
    obs = [r.p] + r.lo
    zs = []
    for i, a in enumerate(head):
        l, d = (r.a, r.b) if not i else (r.a + i - 1, r.a + i)
        z = m[r.ar].get((r.hname, a, l, d))
        if not z:
            return dict(meta=1)
        try:
            v = float(z[{"AU": "AU_PPM", "FE": "FE%", "CU": "CU"}[r.el]]) * (
                1e-4 if r.el == "CU" else 1.0
            )
        except (KeyError, ValueError):
            return dict(meta=1)
        if abs(v - obs[i]) > 1.0e-7:
            return dict(meta=1)
        zs.append(z)
    jobs = [z["lab_code"] for z in zs]
    flags = [z["RESPLIT"] for z in zs]
    job_sep = all(jobs) and jobs[0] not in jobs[1:]
    if staff:
        strict = job_sep and flags[0] == "COMP" and all(z == "MRS" for z in flags[1:])
    else:
        strict = job_sep and (
            all(t == "GRM00014" for t in jobs[1:])
            and jobs[0] in ("GRM00011", "GRM00012")
            and flags[0] == "Y"
            if cat
            else all(t == "Y" for t in flags[1:])
        )
    return dict(
        meta=1,
        exact=1,
        job_sep=int(job_sep),
        flag=int(strict),
        parent_job=jobs[0],
        fine_job="|".join(sorted(set(jobs[1:]))),
        flagseq="|".join(flags),
    )


def attach(q):
    m = {}
    frames = []
    for ar in refs:
        x = original(ar)
        cols = ["HOLE_ID", "SAMPNO", "a", "b"]
        x = x[~x.duplicated(cols, keep=False)]
        m[ar] = {tuple(z[u] for u in cols): z for z in x.to_dict("records")}
    v = pd.DataFrame([flag(r, m) for r in q.itertuples(index=False)], index=q.index)
    for col in ["meta", "exact", "job_sep", "flag"]:
        v[col] = v[col].fillna(0).astype(int)
    q = q.join(v)
    q["tier"] = np.select(
        [q.flag == 1, q.exact == 1, q.meta == 1],
        ["marked", "attachment", "unconfirmed"],
        default="archive",
    )
    return q


T = {"AU": 1.0, "CU": 0.3, "FE": 30.0}


def score(w, t):
    result = []
    for z in w.itertuples():
        k = z.k
        M = 1e6 if z.el == "AU" else 100
        j = next(
            (b for b in range(1, k + 1) if k * z.p - M * (k - b) >= b * t - 1e-10), 0
        )
        assert bool(j) == (z.p >= t - 1.0e-10)
        hit = max(z.lo) >= t - 1.0e-10
        miss = max(z.hi) < t - 1.0e-10
        jhit = j > 0 and max(z.lo[:j]) >= t - 1e-10
        jmiss = j > 0 and max(z.hi[:j]) < t - 1e-10
        result.append(
            dict(
                cert=int(j > 0),
                need=j,
                chosen_hit=int(jhit),
                chosen_miss=int(jmiss),
                definite=int(hit),
                negative=int(miss),
                open=int(not hit and not miss),
                possible_exclusion=int(k * z.ph < t - 1e-10),
                fine_total_below=int(np.mean(z.hi) < t - 1e-10),
                redistribution_excluded=int(np.mean(z.hi) < z.p - 1e-10),
                overlap=int(
                    np.mean(z.hi) >= z.p - 1e-10 and np.mean(z.lo) <= z.ph + 1e-10
                ),
            )
        )
    return w.join(pd.DataFrame(result, index=w.index))


def summary(w, scope, t):
    s = score(w, t)
    g = s[s.cert == 1]
    a = s[s.possible_exclusion == 1]
    return dict(
        scope=scope,
        element=w.el.iloc[0],
        T=t,
        pairs=len(w),
        reports=w.ar.nunique(),
        holes=w.h.nunique(),
        fine_positive=s.definite.sum(),
        fine_unknown=s.open.sum(),
        cert=len(g),
        cert_reports=g.ar.nunique(),
        cert_holes=g.h.nunique(),
        multi=(g.need > 1).sum(),
        fine_hit=g.definite.sum(),
        fine_fail=g.negative.sum(),
        fine_open=g.open.sum(),
        chosen_hit=g.chosen_hit.sum(),
        chosen_fail=g.chosen_miss.sum(),
        mean_below=g.fine_total_below.sum(),
        below_parent=g.redistribution_excluded.sum(),
        conservation_compatible=s.overlap.sum(),
        excluded=len(a),
        excl_positive=a.definite.sum(),
        unresolved_hit=s.definite.sum() - g.definite.sum() - a.definite.sum(),
    )


def main():
    q = attach(read_table(P / "raw_match.json"))
    store_table(q, "audited.json")
    x = (
        q[q.meta == 1]
        .groupby(["ar", "el"])
        .agg(
            n=("ar", "size"),
            matches=("exact", "sum"),
            separate_submission=("job_sep", "sum"),
            marked=("flag", "sum"),
        )
        .reset_index()
    )
    x.to_csv(D / "attachment_audit.csv", index=False)
    print(x.to_string(index=False))
    a = []
    b = []
    pub = []
    tune = []
    for el, w in q.groupby("el"):
        t = T[el]
        for n, h in [
            ("archive", w),
            ("point", w[w.pt]),
            ("1m", w[w.one_m == 1]),
            ("different_job", w[w.jobs_separate == 1]),
            ("documented", w[w.documented == 1]),
            ("matched", w[w.exact == 1]),
            ("marked", w[w.flag == 1]),
        ]:
            if len(h):
                for z in {
                    "AU": [0.1, 0.3, 0.5, 1.0, 5.0],
                    "CU": [0.1, 0.3, 0.5, 1.0],
                    "FE": [25.0, 30.0, 35.0, 40.0],
                }[el]:
                    a.append(summary(h, n, z))
        for ar, h in w.groupby("ar"):
            b.append(summary(h, ar, t))
            h = h[h.flag == 1]
            if len(h):
                a.append(summary(h, ar + "_marked", t))
        for r in score(w, t).itertuples():
            pub.append(
                dict(
                    ar=r.ar,
                    hole=r.hname,
                    id=r.h,
                    element=el,
                    a=r.a,
                    b=r.b,
                    k=r.k,
                    refs=r.refs,
                    provenance=r.tier,
                    coarse=r.p,
                    coarse_upper=r.ph,
                    fine_minmax=max(r.lo),
                    fine_maxmax=max(r.hi),
                    mean_lower=r.mean_low,
                    mean_upper=r.mean_high,
                    T=t,
                    minK=r.need,
                    determinate_hit=r.definite,
                    definite_fail=r.negative,
                    excluded=r.possible_exclusion,
                    chosen_hit=r.chosen_hit,
                    chosen_fail=r.chosen_miss,
                    jobA=r.parent_job,
                    jobB=r.fine_job,
                    flags=r.flagseq,
                )
            )
        for n, h in [("archive", w), ("marked", w[w.flag == 1])]:
            for err in [0, 0.01, 0.05, 0.1, 0.2, 0.3, 0.5]:
                j = h[h.p * (1 - err) >= t - 1e-10]
                tune.append(
                    dict(
                        el=el,
                        scope=n,
                        T=t,
                        err=err,
                        n=len(h),
                        retained=len(j),
                        hit=(j.one_low >= t).sum(),
                        miss=(j.one_high < t).sum(),
                        miss_report=j[j.one_high < t].ar.nunique(),
                        mean_below=(j.mean_high < t).sum(),
                    )
                )
    a = pd.DataFrame(a)
    a.to_csv(D / "paired_by_threshold.csv", index=False)
    pd.DataFrame(b).to_csv(D / "by_report.csv", index=False)
    pd.DataFrame(pub).to_csv(D / "pair_index.csv", index=False, float_format="%.12g")
    pd.DataFrame(tune).to_csv(D / "deflation.csv", index=False)
    print(
        a[
            (a["T"] == a.element.map(T))
            & (~a.scope.isin(["point", "1m", "documented"]))
        ][
            [
                "scope",
                "element",
                "pairs",
                "fine_positive",
                "cert",
                "multi",
                "fine_hit",
                "fine_fail",
                "mean_below",
                "excluded",
                "excl_positive",
            ]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    main()
