"""Ex ante guarantee under independent coarse and simultaneous split uncertainty."""

from bisect import bisect_right
from itertools import pairwise

from .core import number


def joint_value(task, eta, observed=None):
    """Worst identifiable mean via sparse HiGHS LP. Default: observe all internal parents.

    In world j only candidate j is challenged. Worlds must agree on possible
    split readings, but can have different true grades and allowed totals.
    """
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix

    eta = number(eta)
    observed = set(task.ids if observed is None else observed)
    if eta < 0 or not observed <= task.by_id.keys():
        raise ValueError("invalid reading error or unknown sample")
    limits, rhs, rr, cc, data = [], [], [], [], []

    def variable(maximum):
        limits.append((0, float(maximum)))
        return len(limits) - 1

    def le(pairs, limit):
        for col, value in pairs:
            rr.append(len(rhs))
            cc.append(col)
            data.append(float(value))
        rhs.append(float(limit))

    z = variable(task.cap)
    common = {}
    for j in range(task.count):
        grade = [(z, -1)]
        for s in task.samples:
            totals = []
            for a, b in pairwise(task.cuts(s.sample_id)):
                h = b - a
                x = variable(task.cap)
                totals.append((x, h / s.length))
                if bisect_right(task.edges, a) - 1 == j:
                    grade.append((x, h / task.length))
                if s.sample_id in observed:
                    key = s.sample_id, a
                    if key not in common:
                        common[key] = variable(task.cap)
                    y = common[key]
                    le([(x, 1), (y, -1)], eta)
                    le([(x, -1), (y, 1)], eta)
            lo, hi = task.totals(s)
            le(totals, hi / s.length)
            le([(i, -v) for i, v in totals], -lo / s.length)
        le(grade, 0)
    A = coo_matrix((data, (rr, cc)), shape=(len(rhs), len(limits))).tocsr()
    answer = linprog(
        [1.0] + [0.0] * (len(limits) - 1),
        A_ub=A,
        b_ub=rhs,
        bounds=limits,
        method="highs",
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
        },
    )
    if not answer.success:
        raise RuntimeError(answer.message)
    return float(answer.fun)
