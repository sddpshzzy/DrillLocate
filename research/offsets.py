"""Sensitivity analysis. Each retained start is a task, never treated as an independent observation."""

import numpy as np
import pandas as pd
from chains import E, runs, test
from field import T
from nt_download import D, P, read_table


def alternate(w, t, L=5):
    k = w.k.to_numpy(int)
    p = w.p.to_numpy()
    el = w.el.iloc[0]
    M = 1.0e6 if el == "AU" else 100
    b = k.cumsum()
    a = b - k
    n = b[-1]
    s = np.arange(n - L + 1)[:, None]
    O = np.maximum(0, np.minimum(s + L, b) - np.maximum(s, a))

    def total(x):
        return np.maximum(0, p * k - M * (k - x)).sum()

    for start in range(n - 2 * L + 1):
        for m in range(2, min(5, (n - start) // L) + 1):
            u = O[start : start + m * L : L]
            if total(u.sum(axis=0)) / (L * m) < t - E:
                continue
            if all(
                total(u[idx].sum(0)) < t * L * len(idx) - E
                for mask in range(1, 2**m - 1)
                for idx in [[l for l in range(m) if (mask >> l) & 1]]
            ):
                yield test(w, L, t, "shift", fix=(start, m))
            break


def main():
    x = read_table(P / "audited.json")
    out = []
    res = []
    pp = []
    for tag, q in [("all", x), ("marked", x[x.flag == 1])]:
        for el, rows in q.groupby("el"):
            N = 0
            count = 0
            rr = []
            for w in runs(rows):
                if w.k.sum() < 10:
                    continue
                N += 1
                count += w.k.sum() - 9
                for v in alternate(w, T[el]):
                    v["scope"] = tag
                    rr.append(v)
                z = test(w, 5, T[el], tag)
                if z["K"] > 1 and tag == "all":
                    low = np.concatenate(w.lo)
                    k = w.k.to_numpy(int)
                    a = k.cumsum() - k
                    b = a + k
                    m = (
                        w.refs.map(lambda s: s.split("|")[0])
                        .isin(z["seq_query"].split("|"))
                        .to_numpy()
                    )
                    for j in range(z["K"]):
                        l = z["position"] + 5 * j
                        o = np.maximum(0, np.minimum(l + 5, b) - np.maximum(l, a))
                        g = np.maximum(0, w.p.to_numpy() * k - 100 * (k - o))
                        pre = g.sum() / 5
                        for i in np.flatnonzero(m):
                            g[i] = low[max(a[i], l) : min(b[i], l + 5)].sum()
                        pp.append(
                            dict(
                                hole=z["hole"],
                                el=el,
                                start=z["depth"] + l,
                                joint=z["V"],
                                before=pre,
                                query=z["seq_query"],
                                after=g.sum() / 5,
                                observed=low[l : l + 5].mean(),
                                chosen=int(z["success_depth"] == z["depth"] + l),
                            )
                        )
            out += rr
            res.append(
                dict(
                    scope=tag,
                    el=el,
                    chains=N,
                    starts=count,
                    lists=len(rr),
                    in_chains=len(set((r["ar"], r["h"], r["depth"]) for r in rr)),
                    reports=len(set(r["ar"] for r in rr)),
                    collective=sum(v["guarantee"] for v in rr),
                    preselect=sum(v["inlist_mean"] for v in rr),
                    **{
                        s: sum(v["seq"] == s for v in rr)
                        for s in ("hit", "fail", "open", "stop")
                    },
                    multi_round_bound=sum(v["worst"] > 1 for v in rr),
                )
            )
    for arr, f in [
        (res, "shift_summary"),
        (out, "shift_tasks"),
        (pp, "worked_examples"),
    ]:
        y = pd.DataFrame(arr)
        y.to_csv(D / (f + ".csv"), index=False, float_format="%.10g")
        if arr != out:
            print(y.to_string(index=False))


if __name__ == "__main__":
    main()
