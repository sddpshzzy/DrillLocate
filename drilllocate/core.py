"""Exact certificates for one borehole and a fixed train of adjacent windows."""

from bisect import bisect_right
from dataclasses import dataclass
from fractions import Fraction
from itertools import accumulate, pairwise

from .costs import median_bill, two_batch


def number(x):
    """Interpret decimals as written, including CSV strings and scientific notation."""
    try:
        return Fraction(str(x))
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError(f"expected a finite number, got {x!r}") from exc


@dataclass(frozen=True)
class Sample:
    sample_id: str
    from_m: Fraction
    to_m: Fraction
    grade: Fraction
    cost: Fraction = 1

    def __post_init__(self):
        for name in ("from_m", "to_m", "grade", "cost"):
            object.__setattr__(self, name, number(getattr(self, name)))
        if not isinstance(self.sample_id, str) or not self.sample_id.strip():
            raise ValueError("every sample needs a text identifier")
        if (
            self.from_m < 0
            or self.from_m >= self.to_m
            or self.grade < 0
            or self.cost < 0
        ):
            raise ValueError(f"invalid depths, grade or cost for {self.sample_id}")

    @property
    def length(self):
        return self.to_m - self.from_m


class Task:
    """One complete depth interval. All internal indices are zero-based and half-open."""

    def __init__(self, samples, *, start, length, count, threshold, cap, delta_pct=0):
        self.start, self.length, self.threshold, self.cap, self.delta_pct = map(
            number, (start, length, threshold, cap, delta_pct)
        )
        if type(count) is not int or count < 1 or self.start < 0 or self.length <= 0:
            raise ValueError(
                "require nonnegative start, positive length and positive integer count"
            )
        if not 0 < self.threshold <= self.cap or not 0 <= self.delta_pct <= 100:
            raise ValueError("require 0 < threshold <= cap and 0 <= delta_pct <= 100")
        self.count = count
        self.edges = [self.start + j * self.length for j in range(count + 1)]
        ordered = sorted(samples, key=lambda s: s.from_m)
        if len({s.sample_id for s in ordered}) != len(ordered):
            raise ValueError("duplicate sample ID in this hole")
        if any(s.grade > self.cap for s in ordered):
            raise ValueError("grade above the supplied cap")
        if any(a.to_m > b.from_m for a, b in pairwise(ordered)):
            raise ValueError("overlapping coarse assays")
        self.samples = [
            s for s in ordered if s.to_m > self.start and s.from_m < self.edges[-1]
        ]
        if (
            not self.samples
            or self.samples[0].from_m > self.start
            or self.samples[-1].to_m < self.edges[-1]
            or any(a.to_m != b.from_m for a, b in pairwise(self.samples))
        ):
            raise ValueError("incomplete coverage of the candidate windows")
        self.by_id = {s.sample_id: s for s in self.samples}
        self.lower, self.upper, self.places = self._prefix(self.samples)
        self.boundaries = self.places[1:-1]
        self.ids = tuple(dict.fromkeys(x for x in self.boundaries if x is not None))

    def totals(self, s):
        m = s.grade * s.length
        d = m * self.delta_pct / 100
        return m - d, min(m + d, self.cap * s.length)

    def _prefix(self, samples, observed=frozenset()):
        """Lower and upper cumulative envelopes on the lower-total slice."""
        low, high, owners = [], [], []
        before, i = 0, 0
        for x in self.edges:
            while x > samples[i].to_m:
                s = samples[i]
                before += (
                    s.grade * s.length if s.sample_id in observed else self.totals(s)[0]
                )
                i += 1
            s = samples[i]
            m = s.grade * s.length if s.sample_id in observed else self.totals(s)[0]
            low.append(before + max(0, m - self.cap * (s.to_m - x)))
            high.append(before + min(m, self.cap * (x - s.from_m)))
            owners.append(s.sample_id if s.from_m < x < s.to_m else None)
        return low, high, owners

    def minimum(self, i, j):
        """Least possible average across windows i,...,j-1."""
        if not 0 <= i < j <= self.count:
            raise ValueError("invalid window range")
        return max(Fraction(0), self.lower[j] - self.upper[i]) / ((j - i) * self.length)

    def _witness(self):
        # Latest affordable left endpoint minimises distinct nonnegative charges
        # at a fixed right endpoint. A dominated earlier endpoint can be dropped.
        index = {x: i for i, x in enumerate(self.ids)}
        prefix = list(accumulate((self.by_id[x].cost for x in self.ids), initial=0))
        left, right = [], []
        next_index = len(index)
        for x in reversed(self.places[1:-1]):
            if x is not None:
                next_index = index[x]
            left.append(next_index)
        left.reverse()
        left.append(len(index))
        last = 0
        for x in [None] + self.places[1:-1]:
            if x is not None:
                last = index[x] + 1
            right.append(last)
        best = None
        keys, starts = [], []
        target = self.length * self.threshold
        for b in range(1, self.count + 1):
            a = b - 1
            key = self.upper[a] - a * target
            while keys and keys[-1] >= key:
                keys.pop()
                starts.pop()
            keys.append(key)
            starts.append(a)
            h = bisect_right(keys, self.lower[b] - b * target)
            if h == 0:
                continue
            a = starts[h - 1]
            lo, hi = left[a], right[b - 1]
            if b == a + 1 or lo >= hi:
                bill = size = 0
            else:
                bill, size = prefix[hi] - prefix[lo], hi - lo
            choice = (bill, size, b - a, a, b)
            if best is None or choice < best:
                best = choice
        return None if best is None else best[-2:]

    def cuts(self, sample_id):
        """Full list of breakpoints, retaining both outside fragments."""
        s = self.by_id[sample_id]
        j = bisect_right(self.edges, s.from_m)
        out = [s.from_m]
        while j < len(self.edges) and self.edges[j] < s.to_m:
            out.append(self.edges[j])
            j += 1
        return out + [s.to_m]

    def crossing(self, a, b):
        return tuple(dict.fromkeys(x for x in self.places[a + 1 : b] if x is not None))

    def plan(self):
        """Return exact existence and minimum static cost, then price the witness."""
        witness = self._witness()
        result = dict(
            exists=witness is not None,
            inclusion_minimal=witness == (0, self.count),
            full_mean_lower=self.minimum(0, self.count),
            witness=witness,
            single_lower=[self.minimum(j, j + 1) for j in range(self.count)],
        )
        if witness is None:
            return result
        ids = self.crossing(*witness)
        costs = [self.by_id[x].cost for x in ids]
        bill, first = two_batch(costs)
        result.update(
            witness_mean_lower=self.minimum(*witness),
            static_ids=ids,
            static_cost=sum(costs),
            median_queries=len(ids).bit_length(),
            median_cost=median_bill(costs),
            two_batch_cost=bill,
            two_batch_first=[ids[i] for i in first],
            two_batch_queries=two_batch([1] * len(ids))[0],
        )
        return result

    def _condition(self, opened):
        rows = []
        for s in self.samples:
            if s.sample_id not in opened:
                rows.append(s)
                continue
            cuts = self.cuts(s.sample_id)
            values = [number(x) for x in opened[s.sample_id]]
            if len(values) != len(cuts) - 1 or not all(
                0 <= x <= self.cap for x in values
            ):
                raise ValueError(
                    f"{s.sample_id}: need one bounded grade per complete fragment"
                )
            mass = sum((b - a) * v for (a, b), v in zip(pairwise(cuts), values))
            lo, hi = self.totals(s)
            if not lo <= mass <= hi:
                raise ValueError(
                    f"{s.sample_id}: split total outside admissible coarse interval"
                )
            rows.extend(
                Sample(s.sample_id, a, b, v)
                for (a, b), v in zip(pairwise(cuts), values)
            )
        return self._prefix(rows, opened)[:2]

    def advance(self, readings=None, policy="median"):
        """Replay complete batches in order. Never inspect a later batch to choose an earlier one."""
        if policy not in ("median", "static", "two"):
            raise ValueError("policy must be median, static or two")
        available = dict(readings or {})
        plan = self.plan()
        if not plan["exists"]:
            if available:
                raise ValueError("no certified query path for this list")
            return dict(status="unresolved", batches=[], spent=0)
        a, b = plan["witness"]
        log, opened = [], {}
        low, high = self.lower, self.upper
        while True:
            j = max(range(a, b), key=lambda q: low[q + 1] - high[q])
            bound = max(0, low[j + 1] - high[j]) / self.length
            spent = sum(self.by_id[x].cost for x in opened)
            if bound >= self.threshold:
                if available:
                    raise ValueError(
                        "unused readings outside the requested policy path"
                    )
                return dict(
                    status="located",
                    window=j,
                    from_m=self.edges[j],
                    to_m=self.edges[j + 1],
                    grade_lower=bound,
                    batches=log,
                    spent=spent,
                )
            remaining = self.crossing(a, b)
            if policy == "median":
                ask = [remaining[len(remaining) // 2]]
            elif policy == "two" and not log:
                ask = plan["two_batch_first"]
            else:
                ask = list(remaining)
            if any(x not in available for x in ask):
                if available:
                    raise ValueError(
                        "provide the entire requested batch, in policy order"
                    )
                return dict(
                    status="query",
                    cuts={x: self.cuts(x) for x in ask},
                    batches=log,
                    spent=spent,
                    next_cost=sum(self.by_id[x].cost for x in ask),
                )
            opened.update({x: available.pop(x) for x in ask})
            low, high = self._condition(opened)
            log.append(ask)
            separators = set(ask)
            cuts = (
                [a] + [j for j in range(a + 1, b) if self.places[j] in separators] + [b]
            )
            eligible = [
                (l, r)
                for l, r in pairwise(cuts)
                if low[r] - high[l] >= self.threshold * self.length * (r - l)
            ]
            if not eligible:
                raise ArithmeticError("no admissible branch after exact conditioning")
            a, b = max(eligible, key=lambda z: (low[z[1]] - high[z[0]]) / (z[1] - z[0]))
