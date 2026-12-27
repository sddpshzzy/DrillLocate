# Algorithms and numerical conventions

## Exact screening

There are k equal adjacent windows of length L and n mutually disjoint
parent samples. One uniform cap M bounds the grade everywhere. Window
means and parent means use the same additive length measure. The model
requires access to all depth-resolved pieces of a queried parent. An assay
on a homogenized pulp cannot reconstruct those pieces.

For sample i of length d, set m to its lowest allowed grade integral.
Increasing any total cannot worsen a pre-observation lower bound, so each
unread sample may take its lowest total. At an edge x in sample [u,v],
let B be the sum of these totals before that sample. The lower and upper
cumulative envelopes on this fixed-total slice are

```
Fmin(x) = B + max(0, m - M (v-x))
Fmax(x) = B + min(m, M (x-u))
```

The least integral over [x,y] is max(0, Fmin(y) − Fmax(x)).
This also holds when both ends fall inside one parent by direct subtraction
of outside capacity. At a positive threshold T an interval succeeds precisely
when Fmax(x) − Tx is at most Fmin(y) − Ty.

For completeness, the flow-cut characterization of collective success
requires a nonempty subset J whose minimum integral meets the sum of its
thresholds. Each sample can send grade integral to its covered windows
and to the exterior up to their respective capacities. The required amount
in J is the sample total minus all capacity outside J, truncated below at
zero. A disconnected successful J implies a successful interval in this
common-cap setting. At a gap, only a sample reaching selected windows on
both sides can link them. If no such sample contributes a positive required
amount, the cut splits and one side succeeds. Otherwise filling the gap adds
M times its length to the required amount. Repeating gives an interval.
If filling a gap produced the full list, the added surplus covers the loss
from trimming an end window because all windows have equal lengths and
trimming loses at most ML. Thus a proper successful subset also gives a
proper successful interval.

To identify a position after reading a static set, join neighboring windows
across each boundary strictly inside a queried parent. A successful
component suffices because each unread parent touches at most one of its
windows. Conversely, if each component has an all-low explanation, the
queried readings from those explanations can coexist across components.
Every candidate then has a failing explanation under that same transcript.
An interval witness therefore costs just the sum of fees for its distinct
internal parents. A successful interval with a boundary exactly on an
assay endpoint can be reduced to one successful side.

The search stores nondominated left edges in increasing order of adjusted
upper envelope. For each right edge, binary search returns the latest
feasible left edge. Nonnegative fees make it the cheapest such start.
Prefix sums charge each parent only once even if it spans many boundaries.
Sorting takes O(n log n), screening takes O(n + k log k) time and O(n + k)
space, counting rational operations. Bit complexity also depends on input
precision.

## Exact queries and limited rounds

The minimum-cost, then shortest, successful witness is inclusion-minimal.
Its r distinct internal parents act as ordered separators. After a query,
the implementation substitutes every observed piece, verifies total
compatibility, and splits the current witness at the queried internal
boundaries. Unread samples cannot couple the resulting blocks. At least
one block retains sufficient minimum integral. We continue with the
greatest qualifying lower average and break ties toward shallower depths.

An upper median leaves at most floor(r/2) separators. The worst number
of queries is ceil(log2(r+1)). On the hard profiles in the accompanying
study, r+1 different single-window successes produce only two replies per
queried parent. These profiles give the matching lower bound and require
all r static queries. The benchmark constructs such profiles by perturbing
successive cumulative integrals in a constant-grade chain.

For a first batch S the worst bill equals the sum of fees in S plus the
largest fee sum of a remaining contiguous gap. At unit fees, a balanced
first batch of size a costs a + floor(r/(a+1)) in total. Enumerating a
takes linear time. With unequal fees, each possible second-round cap is
a contiguous gap sum. For a fixed cap the first-batch problem is a shortest
path between virtual endpoints with each selected separator charged once.
A monotone deque maintains the cheapest predecessor with an admissible
gap. The worst-case implementation costs O(r³) time and O(r²) space.
Use unit fees for large screening tasks. These work estimates exclude
sample preparation, transport and costs shared between different lists.

## Independent LP and tests

The LP creates a complete profile for each candidate j. Within profile j
the target window's mean must be at most a common objective z. Each
parent mean obeys its full lower and upper limits in every profile.
For every observed piece a single reading y is shared across profiles,
and every corresponding true mean lies in [y−eta,y+eta]. Minimize z.
Unobserved pieces may differ across profiles. This sparse implementation
uses piece grades with length fractions and HiGHS through SciPy. Variable
and row counts scale as O(k(n+k)). Numerical equality requires care.
This module is intended for modest lists.

The [reference benchmark](benchmark_reference.json) contains 240 seeded
random tasks with 1–6 windows. The independent subset oracle checked 4,670
nonempty window subsets and 763 internal query sets. In 480 LP solves at
zero reading error with no queries or all internal queries, the largest
absolute difference from the oracle was 4.27e-14 or less. Exhaustive
comparison covered 28,844 possible nonempty first batches over 240 fee
vectors. The policy tests covered 228 unique-success paths. These checks
test implementation consistency on synthetic problems.

On the reference arm64 system, the five-repeat median time from synthetic
sample construction through planning for 10,000 windows and 10,001 parents
was 0.232 s. The corresponding static, median and two-batch query counts
were 9,999, 14 and 198. Timing excludes file operations, LP solves,
conditioning and archive replay. This is a unit-fee timing.
