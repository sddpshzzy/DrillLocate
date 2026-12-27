"""Deterministic validation and end-to-end planner timings. No network or mine data."""

import json
import platform
import random
from fractions import Fraction as F
from itertools import combinations
from math import inf
from statistics import median
from time import perf_counter

from drilllocate import Sample, Task, joint_value, two_batch


def chain(k):
    # Every window can be the sole success. All k-1 internal boundaries are distinct.
    bounds = [0] + [2 * j - 1 for j in range(1, k + 1)] + [2 * k]
    rows = [
        Sample(str(i), a, b, 30) for i, (a, b) in enumerate(zip(bounds, bounds[1:]))
    ]
    return Task(rows, start=0, length=2, count=k, threshold=30, cap=100)


def powerset(n):
    for i in range(n + 1):
        yield from combinations(range(n), i)


def direct(task):
    """Independent exhaustive flow cuts using raw sample intersections."""
    columns = []
    for s in task.samples:
        columns.append(
            [
                max(0, min(s.to_m, r) - max(s.from_m, l))
                for l, r in zip(task.edges, task.edges[1:])
            ]
        )

    def contribution(i, subset):
        s = task.samples[i]
        outside = s.length - sum(columns[i][j] for j in subset)
        return max(0, task.totals(s)[0] - task.cap * outside)

    unit = [
        [contribution(i, [j]) for j in range(task.count)] for i in range(len(columns))
    ]
    cuts = []
    for subset in powerset(task.count):
        if not subset:
            continue
        bounds = [contribution(i, subset) for i in range(len(columns))]
        base = [sum(row[j] for j in subset) for row in unit]
        cuts.append((subset, sum(base), [u - v for u, v in zip(bounds, base)]))

    def value(chosen):
        return max(
            F(base + sum(diff[i] for i in chosen), len(subset) * task.length)
            for subset, base, diff in cuts
        )

    index = [i for i, row in enumerate(columns) if sum(h > 0 for h in row) > 1]
    before = value([])
    after = value(index)
    minimal = after >= task.threshold and all(
        base + sum(diff) < task.threshold * len(s) * task.length
        for s, base, diff in cuts
        if len(s) < task.count
    )
    best = inf
    for picks in powerset(len(index)):
        q = [index[j] for j in picks]
        if value(q) >= task.threshold:
            best = min(best, sum(task.samples[j].cost for j in q))
    return before, after, minimal, best, len(cuts), 2 ** len(index)


def batch_brute(fees):
    best = inf
    for q in powerset(len(fees)):
        if not q:
            continue
        bounds = [-1, *q, len(fees)]
        second = max(sum(fees[i + 1 : j]) for i, j in zip(bounds, bounds[1:]))
        best = min(best, sum(fees[i] for i in q) + second)
    return best


def validate(n=240, seed=602314):
    rng = random.Random(seed)
    worst = 0.0
    counters = dict(cuts=0, static_subsets=0, certified=0, minimal=0, allocations=0)
    for _ in range(n):
        k = rng.randint(1, 6)
        inner = sorted(
            rng.sample(range(1, 4 * k + 3), rng.randint(0, min(7, 4 * k + 2)))
        )
        ends = [0, *inner, 4 * k + 3]
        samples = [
            Sample(str(i), a, b, rng.randrange(11) * 10, rng.randrange(9))
            for i, (a, b) in enumerate(zip(ends, ends[1:]))
        ]
        t = Task(
            samples,
            start=1,
            length=4,
            count=k,
            threshold=rng.choice([20, 40, 50, 60, 80]),
            cap=100,
            delta_pct=rng.choice([0, 0, 1, 10]),
        )
        before, after, minimal, best, subsets, actions = direct(t)
        plan = t.plan()
        assert plan["exists"] == (after >= t.threshold)
        assert plan["inclusion_minimal"] == minimal
        assert plan.get("static_cost", inf) == best
        assert max(plan["single_lower"]) == before
        for x, expected in [((), before), (t.ids, after)]:
            worst = max(worst, abs(joint_value(t, 0, x) - float(expected)))
        assert worst < 1e-7
        counters["cuts"] += subsets
        counters["static_subsets"] += actions
        counters["certified"] += int(plan["exists"])
        counters["minimal"] += int(minimal)
        fees = [rng.randrange(12) for i in range(rng.randint(1, 9))]
        cost, first = two_batch(fees)
        boundaries = [-1, *first, len(fees)]
        outlay = sum(fees[j] for j in first)
        assert cost == outlay + max(
            sum(fees[i + 1 : j]) for i, j in zip(boundaries, boundaries[1:])
        )
        assert cost == batch_brute(fees)
        counters["allocations"] += 2 ** len(fees) - 1
    return dict(
        seed=seed, cases=n, lp_solves=2 * n, max_abs_lp_difference=worst, **counters
    )


def route_check():
    paths = 0
    for k in [2, 3, 4, 5, 7, 8, 16, 31]:
        task = chain(k)
        # Exact profiles with a unique high window, each read has only two possible values.
        plan = task.plan()
        for mode, key in [
            ("static", "static_cost"),
            ("median", "median_queries"),
            ("two", "two_batch_queries"),
        ]:
            worst = 0
            for target in range(k):
                known = {}
                while True:
                    event = task.advance(known, mode)
                    if event["status"] == "located":
                        assert event["window"] == target
                        worst = max(worst, event["spent"])
                        paths += 1
                        break
                    assert event["status"] == "query"
                    for sid in event["cuts"]:
                        j = int(sid)
                        change = F(k - j, k) if target < j else -F(j, k)
                        known[sid] = (30 + change, 30 - change)
            assert worst == plan[key], (k, mode, worst, plan[key])
    return paths


def main():
    if not __debug__:
        raise RuntimeError("validation needs assertions enabled")
    import numpy
    import scipy

    report = dict(
        python=platform.python_version(),
        platform=platform.system(),
        cpu=platform.machine(),
        scipy=scipy.__version__,
        numpy=numpy.__version__,
        validation=validate(),
        routes=route_check(),
        timings=[],
    )
    for k in (10, 100, 1000, 10000):
        observations = []
        for _ in range(5):
            clock = perf_counter()
            result = chain(k).plan()
            observations.append(perf_counter() - clock)
            assert result["inclusion_minimal"] and len(result["static_ids"]) == k - 1
        report["timings"].append(
            dict(
                windows=k,
                static=k - 1,
                median=result["median_queries"],
                two_batch=result["two_batch_queries"],
                median_seconds=median(observations),
                times=observations,
            )
        )
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
