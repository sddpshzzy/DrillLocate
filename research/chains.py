"""Cross-support transfer on consecutive whole one-metre reassays, selected historically. No filled short values."""

import numpy as np
import pandas as pd
from field import T
from nt_download import D, P, read_table

E = 1e-8


def runs(x):
    x = x[x.one_m.eq(1)].sort_values(["el", "ar", "h", "a"])
    gid = (
        (x.h != x.h.shift())
        | (x.ar != x.ar.shift())
        | (x.el != x.el.shift())
        | (x.a != x.b.shift())
    ).cumsum()
    for _, w in x.groupby(gid):
        w = w.reset_index(drop=True)
        if w.k.sum() >= 4:
            yield w


def build(k, p, M, L, t, fix=None):
    # Geometry, public coarse readings, threshold and pointwise cap only.
    b = k.cumsum()
    n = b[-1]
    a = b - k

    def windows(length):
        s = np.arange(n - length + 1)[:, None]
        o = np.maximum(0, np.minimum(s + length, b) - np.maximum(s, a))
        return (
            o,
            np.sum(np.maximum(0, p * k - M * (k - o)), axis=1) / length,
            np.sum(o * p, axis=1) / length,
        )

    O, ind, nom = windows(L)
    baseline = int(np.argmax(np.round(nom, 9)))
    sole = int(np.argmax(np.round(ind, 9)))
    for j in range(1, min(5, n // L) + 1):
        if fix and j != fix[1]:
            continue
        ov, lb, _ = windows(j * L)
        pos = fix[0] if fix else int(np.argmax(np.round(lb, 9)))
        if lb[pos] < t - E:
            continue
        ii = pos + L * np.arange(j)
        oun = O[ii, :]
        inside = np.flatnonzero(np.sum(oun > 0, axis=0) > 1)
        if j > 1:
            assert (ind[ii] < t - E).all() and len(inside) > 0
            for mask in range(1, 2**j - 1):
                idx = [m for m in range(j) if (mask >> m) & 1]
                assert (
                    np.maximum(0, p * k - M * (k - oun[idx].sum(0))).sum()
                    < L * len(idx) * t - E
                )
        return baseline, sole, ii, inside, nom, lb[pos], oun
    return baseline, sole, [], [], nom, None, None


def test(w, L, t, scope, fix=None):
    k = w.k.to_numpy(int)
    p = w.p.to_numpy()
    el = w.el.iloc[0]
    M = 1.0e6 if el == "AU" else 100
    baseline, sole, ii, inside, nom, lb, oun = build(k, p, M, L, t, fix)
    a = k.cumsum() - k
    b = a + k
    nt = int(sum(k))
    low = np.concatenate(w.lo)
    hi = np.concatenate(w.hi)
    y = np.convolve(low, np.ones(L) / L, mode="valid")
    z = np.convolve(hi, np.ones(L) / L, mode="valid")

    def hit(l):
        return int(y[l] >= t - E)

    # A coarse minimum can only be used if sufficient recovery is observed.
    def point(j):
        if j is None:
            return "stop"
        return "hit" if hit(j) else ("fail" if z[j] < t - E else "open")

    rec = dict(
        scope=scope,
        ar=w.ar.iloc[0],
        h=w.h.iloc[0],
        hole=w.hname.iloc[0],
        depth=w.a.iloc[0],
        element=el,
        L=L,
        T=t,
        n=1,
        metres=nt,
        K=len(ii),
        position=(int(ii[0]) if len(ii) else -1),
        V=lb,
        required=len(inside),
        any_known=int(y.max() >= t - E),
        ordinary_hit=hit(baseline),
        best_bound_hit=hit(sole),
    )
    if not len(ii):
        return rec
    d = ii[0]
    r = len(inside)
    certcap = int(np.ceil(np.log2(r + 1)))
    all_cert = ii[int(np.argmax(np.round(nom[ii], 9)))]
    # For revealed samples substitute measured fine values, including their change of total.
    # Unrevealed whole samples keep the original coarse reports. Censored fine readings use zero lower limits.
    new = np.zeros((len(ii), len(k)))
    for l, s in enumerate(ii):
        for j in inside:
            new[l, j] = low[max(a[j], s) : min(b[j], s + L)].sum()

    def bound(left, right, opened):
        o = oun[left:right].sum(0)
        v = np.maximum(0, k * p - M * (k - o))
        for f in opened:
            v[f] = new[left:right, f].sum()
        return float(v.sum() / ((right - left) * L))

    def decide(left, right, opened):
        vals = np.array([bound(i, i + 1, opened) for i in range(left, right)])
        i = int(np.argmax(np.round(vals, 9)))
        return ii[left + i] if vals[i] >= t - E else None

    # Median sample, conditional on the entire transcript. Tests only query results when the query is made.
    A, B = 0, len(ii)
    opened = []
    ans = None
    while True:
        ans = decide(A, B, opened)
        if ans is not None:
            break
        remain = [j for j in inside if j not in opened and sum(oun[A:B, j] > 0) >= 2]
        if not remain:
            break
        f = remain[len(remain) // 2]
        opened.append(int(f))
        cuts = [A] + [l for l in range(A + 1, B) if a[f] < ii[l] < b[f]] + [B]
        assert len(cuts) >= 3
        vals = [bound(l, r1, opened) for l, r1 in zip(cuts, cuts[1:])]
        if max(vals) < t - E:
            break
        best = int(np.argmax(np.round(vals, 9)))
        A, B = cuts[best : best + 2]
    assert len(opened) <= certcap
    st = decide(0, len(ii), inside)
    fail = sum(hi[l:u].sum() < q * (u - l) - E for l, u, q in zip(a, b, p))
    if all(low[l:u].sum() >= q * (u - l) - 1.0e-10 for l, u, q in zip(a, b, p)):
        assert ans is not None and z[ans] >= t - E and st is not None and z[st] >= t - E
    rec.update(
        guarantee=int(y[ii].max() >= t - E),
        all_below=int(z[ii].max() < t - E),
        inlist_mean=hit(all_cert),
        seq=point(ans),
        stat=point(st),
        calls=len(opened),
        worst=certcap,
        success_depth=(w.a.iloc[0] + ans if ans is not None else np.nan),
        seq_query="|".join(w.refs.iloc[o].split("|")[0] for o in opened),
        violating_parent_count=fail,
    )
    return rec


def main():
    x = read_table(P / "audited.json")
    rows = []
    for tag, q in [
        ("all", x),
        ("marked", x[x.flag == 1]),
        ("Roper", x[x.ar == "CR2011-0704"]),
    ]:
        for w in runs(q):
            el = w.el.iloc[0]
            n = w.k.sum()
            for L in [5, 2]:
                if n < 2 * L:
                    continue
                for t in {
                    "AU": [0.1, 0.3, 0.5, 1.0, 5.0],
                    "CU": [0.1, 0.3, 0.5, 1.0],
                    "FE": [25.0, 30.0, 35.0, 40.0],
                }[el]:
                    rows.append(test(w, L, t, tag))
    y = pd.DataFrame(rows)
    out = []
    for (s, el, L, t), h in y.groupby(["scope", "element", "L", "T"]):
        z = h[h.K > 1]
        out.append(
            dict(
                scope=s,
                el=el,
                L=L,
                T=t,
                chains=len(h),
                n_reports=h.ar.nunique(),
                positive=h.any_known.sum(),
                one=(h.K == 1).sum(),
                multi=len(z),
                multi_reports=z.ar.nunique(),
                multi_holes=z.h.nunique(),
                collective=z.guarantee.sum(),
                none=z.all_below.sum(),
                baseline=z.ordinary_hit.sum(),
                within=z.inlist_mean.sum(),
                required=z.required.sum(),
                worst=z.worst.sum(),
                calls=z.calls.sum(),
                **{
                    name + "_" + v: sum(z[name] == v)
                    for name in ["seq", "stat"]
                    for v in ["hit", "fail", "stop", "open"]
                },
            )
        )
    tab = pd.DataFrame(out)
    tab.to_csv(D / "chain_summary.csv", index=False, float_format="%.10g")
    y = y[y["T"] == y.element.map(T)]
    y.to_csv(D / "chain_tasks.csv", index=False, float_format="%.10g")
    print(tab[tab["T"] == tab.el.map(T)].to_string(index=False))


if __name__ == "__main__":
    main()
