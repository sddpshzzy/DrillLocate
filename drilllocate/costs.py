"""Optimal two-batch separation on an ordered set of positive or zero fees."""

from collections import deque
from itertools import accumulate


def two_batch(costs):
    """Return (minimum worst-case bill, zero-based first-batch indices).

    For each possible second-batch fee bound, a shortest path on admissible
    gaps gives the cheapest first batch. A monotone deque makes each pass linear.
    """
    c = tuple(costs)
    n = len(c)
    if any(x < 0 for x in c):
        raise ValueError("negative fee")
    if n == 0:
        return 0, ()
    if len(set(c)) == 1:
        a = min(range(1, n + 1), key=lambda j: j + n // (j + 1))
        return (a + n // (a + 1)) * c[0], tuple(
            j * (n + 1) // (a + 1) - 1 for j in range(1, a + 1)
        )
    prefix = list(accumulate(c, initial=0))
    limits = {prefix[j] - prefix[i] for i in range(n) for j in range(i, n + 1)}
    optimum = None
    for limit in sorted(limits):
        if optimum and limit > optimum[0]:
            break
        # 0 and n+1 are virtual endpoints. Nodes 1,...,n are paid queries.
        active = deque([0])
        dp, parent = [(0, 0)], [None]
        for j in range(1, n + 2):
            while active and prefix[j - 1] - prefix[active[0]] > limit:
                active.popleft()
            if j == n + 1 and active and active[0] == 0:
                active.popleft()  # a nonempty first batch is required
            if not active:
                break
            i = active[0]
            parent.append(i)
            dp.append((dp[i][0] + (c[j - 1] if j <= n else 0), dp[i][1] + 1))
            while active and dp[active[-1]] >= dp[j]:
                active.pop()
            active.append(j)
        if len(dp) != n + 2:
            continue
        first = []
        i = parent[-1]
        while i:
            first.append(i - 1)
            i = parent[i]
        option = (dp[-1][0] + limit, len(first), tuple(reversed(first)))
        if optimum is None or option < optimum:
            optimum = option
    return optimum[0], optimum[2]


def median_bill(costs):
    """Worst total cost of upper-median ordered search, without setup costs."""

    def visit(a, b):
        if a == b:
            return 0
        m = (a + b) // 2
        return costs[m] + max(visit(a, m), visit(m + 1, b))

    return visit(0, len(costs))
