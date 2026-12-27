"""Reporting-unit heterogeneity. Descriptive ranges only; no exchangeability required."""

import numpy as np
import pandas as pd
from field import T, score
from nt_download import D, P, read_table


def main():
    x = read_table(P / "audited.json")
    results = []
    for el, w in x.groupby("el"):
        for scope, v in [
            ("archive", w),
            ("same_report", w[w.ar == w.ReportID]),
            ("marked", w[w.flag == 1]),
            ("roper", w[w.ar == "CR2011-0704"]),
        ]:
            if v.empty:
                continue
            y = score(v, T[el])
            h = y[y.cert == 1]
            if h.empty:
                continue
            r = h.groupby("ar").definite.agg(["sum", "size"])
            rem = (h.definite.sum() - r["sum"]) / (len(h) - r["size"]).replace(
                0, np.nan
            )
            results.append(
                dict(
                    scope=scope,
                    el=el,
                    pairs=len(y),
                    at=len(h),
                    positive=h.definite.sum(),
                    by_report=len(r),
                    unweighted_report_mean=(r["sum"] / r["size"]).mean(),
                    min_after_drop=rem.min(),
                    max_after_drop=rem.max(),
                    max_count=r["size"].max(),
                    mismatch_parent_report=(v.ar != v.ReportID).sum(),
                )
            )
    pd.DataFrame(results).to_csv(
        D / "drop_report.csv", index=False, float_format="%.9g"
    )


if __name__ == "__main__":
    main()
