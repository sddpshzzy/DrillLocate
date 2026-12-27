"""Post hoc, no unmeasured grade credited. All assays in a coarse interval form one query.
The second comparator receives identical support and applies identical stop criteria and costs."""

import numpy as np
import pandas as pd
from chains import E, runs
from nt_download import D, P, read_table


def audit(w, rec, internal):
    k = w.k.to_numpy(int)
    p = w.p.to_numpy()
    a = k.cumsum() - k
    b = a + k
    ids = w.refs.map(lambda s: s.split("|")[0]).tolist()
    lo = np.concatenate(w.lo)
    hi = np.concatenate(w.hi)
    M = 1e6 if rec.element == "AU" else 100
    L = 5
    th = rec.T
    loc = rec.position + L * np.arange(rec.K)
    ov = np.maximum(0, np.minimum(loc[:, None] + L, b) - np.maximum(loc[:, None], a))
    opened = set()
    log = []
    sums = np.zeros_like(ov, dtype=float)
    ceil = sums.copy()

    def reveal(j):
        assert j not in opened
        opened.add(j)
        log.append(ids[j])
        for i, u in enumerate(loc):
            if ov[i, j]:
                sums[i, j] = lo[max(u, a[j]) : min(u + L, b[j])].sum()
                ceil[i, j] = hi[max(u, a[j]) : min(u + L, b[j])].sum()

    if internal and isinstance(rec.seq_query, str):
        for sample in rec.seq_query.split("|"):
            matches = [j for j, s in enumerate(ids) if s == sample]
            assert len(matches) == 1
            reveal(matches[0])
    initial = len(log)
    outcome = "stop"
    chosen = None
    while True:
        unread = ov.copy()
        if opened:
            unread[:, list(opened)] = 0
        l = sums.sum(1) / L
        u = (ceil.sum(1) + unread.sum(1) * M) / L
        if max(l) >= th - E:
            chosen = loc[int(np.argmax(l))]
            outcome = "hit"
            break
        available = np.flatnonzero((u >= th - E) & (unread.sum(1) > 0))
        if not len(available):
            break
        score = l + (unread * p).sum(1) / L
        if (
            internal
            and np.isfinite(rec.success_depth)
            and rec.success_depth - rec.depth in loc[available]
        ):
            z = int(np.where(loc == rec.success_depth - rec.depth)[0][0])
        else:
            z = int(available[np.argmax(np.round(score[available], 9))])
        j = max(
            np.flatnonzero(unread[z]),
            key=lambda j: (round(p[j] * unread[z, j], 9), unread[z, j], -j),
        )
        reveal(j)
    if chosen is not None:
        assert lo[chosen : chosen + L].mean() >= th - E
    assert int(chosen is not None) == rec.guarantee
    return dict(
        order="boundary" if internal else "uniform",
        verified=outcome,
        at=rec.depth + chosen if chosen is not None else np.nan,
        first=initial,
        queries=len(log),
        readings=sum(k[j] for j in opened),
        path="|".join(log),
    )


def main():
    x = read_table(P / "audited.json")
    rows = []
    for name in ["chain_tasks", "shift_tasks"]:
        z = pd.read_csv(D / (name + ".csv"))
        z = z[(z.L == 5) & (z.K > 1)]
        for tag, q in [("all", x), ("marked", x[x.flag == 1])]:
            idx = {
                (v.ar.iloc[0], v.h.iloc[0], v.el.iloc[0], v.a.iloc[0]): v
                for v in runs(q)
            }
            for rec in z[z.scope == tag].itertuples():
                w = idx[rec.ar, str(rec.h), rec.element, rec.depth]
                for g in [True, False]:
                    rows.append(
                        dict(
                            set=name,
                            scope=tag,
                            element=rec.element,
                            report=rec.ar,
                            hole=rec.hole,
                            start=rec.depth + rec.position,
                            K=rec.K,
                            initial_seq=rec.seq,
                            **audit(w, rec, g),
                        )
                    )
    a = pd.DataFrame(rows)
    a.to_csv(D / "confirmation_tasks.csv", index=False, float_format="%.10g")
    b = (
        a.groupby(["set", "scope", "element", "order"])
        .agg(
            n=("K", "size"),
            hit=("at", "count"),
            samples=("queries", "sum"),
            maxsamples=("queries", "max"),
            metres=("readings", "sum"),
        )
        .reset_index()
    )
    b.to_csv(D / "confirmation_cost.csv", index=False)
    print(b[b.scope == "all"].to_string(index=False))
    print(a[(a.hole == "MARC011") & (a.scope == "marked")].to_string(index=False))


if __name__ == "__main__":
    main()
