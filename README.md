# DrillLocate 1.0

Research software for *Optimal reassay design for locating above-cutoff intervals in drillholes*.

Given coarse downhole assays and a fixed list of adjoining equal-length windows,
DrillLocate asks whether at least one of the windows must meet a mean-grade
cutoff. If so, it plans which parent samples need depth-resolved measurements
to identify one such window. A CSV, a cutoff and an upper grade bound suffice
for the first decision. All bundled measurements are synthetic.

## Install and test

Use Python 3.10 or later. From the repository root, the exact planner runs
without installing any dependencies.

```sh
python -m drilllocate --help
python -m unittest discover -s tests -v
```

To install the command in a virtual environment and enable all optional modules,
use the following commands. On Windows activate with `.venv\Scripts\activate`.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install ".[study]"
drilllocate --help
```

Install `.` alone for the planner or `".[lp]"` for the planner and uncertainty
LP. The [tested versions](requirements.txt) are pinned for Python 3.13.
Install them with `python -m pip install -r requirements.txt` for the reference
study. The test suite has 18 tests, three of which require SciPy. The study,
examples and benchmark run from a source checkout.

## Tutorial with a seven-window hole

The [example hole](examples/chain.csv) spans 35 m. Every parent reports a
grade of 30%, six parents cross an internal boundary, and the cutoff is 30%.
Because the total is fixed, at least one of the seven 5 m windows must qualify.
The coarse records alone cannot identify its location.

```sh
python -m drilllocate examples/chain.csv --start 0 --length 5 --count 7 --threshold 30 --cap 100
```

The JSON result includes `exists=true`, `inclusion_minimal=true`, and a first
query for S4 with breakpoints [17.5, 20, 22.5]. Request both fragment grades in
depth order. Query costs count complete parent splits. Six static queries, three
sequential queries or four queries in at most two batches suffice in the worst
case. Here all costs equal one.

Suppose S4 returns grades 20 and 40. The next query is S6. Supply the entire
transcript so far each time. The bundled full transcript uniquely identifies
window 5, covering 25–30 m with a lower mean of 40%.

```sh
python -m drilllocate examples/chain.csv --start 0 --length 5 --count 7 --threshold 30 --cap 100 --readings examples/first.json
python -m drilllocate examples/chain.csv --start 0 --length 5 --count 7 --threshold 30 --cap 100 --readings examples/done.json
python -m drilllocate examples/chain.csv --start 0 --length 5 --count 7 --threshold 30 --cap 100 --policy two --readings examples/two.json
python -m drilllocate examples/chain.csv --start 0 --length 5 --count 7 --threshold 30 --cap 100 --policy static --readings examples/static.json
```

The two-batch policy first requests S3. If its reading is [20,40], it then
requests S4, S5 and S6 together. [The full transcript](examples/two.json)
and the static run reach the same window.

## Input and output contract

- Feed one hole, one geological domain, one analyte and one grade unit per file.
  Use exactly `sample_id,from_m,to_m,grade` with an optional final `cost` column.
  IDs must be unique. Depths are measured along the hole in metres, increasing
  downhole. Do geological domaining before calling the planner. The software
  cannot infer domain boundaries or true thickness.
- Supply positive-length, nonoverlapping samples covering every candidate.
  A sample may extend beyond either end. The planner retains both outside pieces.
  It rejects gaps inside the candidate train. Unknown material requires a
  separate model. Missing values and below-detection codes require explicit
  treatment before planning.
- Give a positive grade cutoff and a justified pointwise cap in the same
  units. Percent grades may use 100 as a physical cap. For gold in g/t a
  physical cap is 1,000,000. A tighter cap requires separate evidence.
  Grades are nonnegative and averaged by length. No density adjustment is made.
- `--delta-pct` is the relative half-width of each original mean, in percent
  from 0 to 100. For example, 1 on grade 30 allows 29.7 to 30.3, clipped to
  physical bounds. The feasible set factors by sample. This assumption
  concerns constraints and imposes no probability distribution.
- The exact planner interprets decimal strings as rationals. Use `--rational`
  to return exact values as strings, including fractions such as "1/3".
  Ordinary JSON output is rounded only for display. Input grade values in
  readings may be numbers or decimal or fraction strings.
- The half-open pair `witness=[a,b]` refers to windows a through b−1, indexed
  from zero. `full_mean_lower` describes the entire list. A qualifying sublist
  can exist even when that number is below the threshold. `single_lower`
  contains the initial marginal bounds. Equality qualifies.
- `status=query` supplies breakpoints per requested ID. Enter one **mean
  grade** per adjacent pair of breakpoints, including any outside pieces.
  `spent` and `next_cost` use the supplied additive nonnegative fee per
  complete parent, default one. Fees can represent a precomputed piece count.
  No setup charge or shared laboratory overhead is assumed.
- `status=located` identifies a particular interval. `status=unresolved`
  means the proposed list lacks the requested unconditional guarantee.
  It still may contain qualifying material. Incomplete batches, unknown IDs,
  inadmissible grades and inconsistent totals raise errors. If exact readings
  are incompatible, stop the exact protocol and investigate recoveries,
  analytical differences and support definitions.

## Python API

```python
from drilllocate import Sample, Task, joint_value

rows = [Sample("X", 0, 10, "31.0")]
task = Task(rows, start=0, length=5, count=2, threshold=30, cap=100)
assert task.plan()["static_ids"] == ("X",)
assert task.cuts("X") == [0, 5, 10]
assert task.advance({"X": [20, 42]}, policy="median")["from_m"] == 5
assert task.minimum(0, 2) == 31
```

`Task.plan()` returns the minimum static bill for the supplied list. With ties
it prefers fewer distinct crossing parents, fewer windows and then shallower
depth. The selected witness is inclusion-minimal. Sequential and two-batch
guarantees apply to this witness. We make no global adaptive optimality claim
over alternative witnesses in a nonminimal input list. `median_cost` prices the
upper-median policy. For unequal fees it need not minimize monetary cost.
`two_batch_cost` and `two_batch_first` optimize the given fees. The separate
`two_batch_queries` field optimizes unit fees and may imply a different policy.
[Algorithms and complexity](METHODS.md) give the model and implementation details.

## Uncertain split readings

```sh
python -m drilllocate examples/short.csv --start 0 --length 5 --count 2 --threshold 30 --cap 100 --delta-pct 1 --eta 1
```

The optional SciPy LP computes the worst identifiable mean **before** observing
any splits. `eta` is an absolute error half-width in grade units, here one
percentage point. The exact-split lower mean is 30.69. The joint LP returns
29.69, below the cutoff. With only the split error the value is 30. The CLI
marks floating-point values within a relative tolerance of 1e-8 of the cutoff
for review. It does not accept actual readings in LP mode. The API
`joint_value(task, eta, observed=None)` uses all distinct internal parents by
default. Pass a list of IDs for another static query set. The returned value
is a float. Exact-split query counts do not carry over to uncertain readings.

## Reproduction

- `python benchmark.py` generates and validates synthetic tasks, executes all
  three policies on unique-success profiles and times the planner. Compare
  the counts with [reference output](benchmark_reference.json). Wall times
  vary by hardware.
- `python reproduce.py --help` exposes the separate historical analysis.
  [Reproduction guide](research/README.md) lists public sources, requirements,
  checksums and expected results. This step is optional and requires external
  records. The archive replay deliberately records mass inconsistencies that
  the strict planner rejects. It estimates no prospective success probability.
- [MIT license](LICENSE) covers this code and documentation. Third-party
  records remain subject to their own terms. No field datasets are bundled.

## Recovering a workload from published counts

Use `python census.py 9 9 13 7` to evaluate the four frequency classes in
the paper. This yields 38 lists, 94 one-batch queries, 74 sequential queries
and 74 queries in at most two batches (38 then at most 36). The script
uses counts alone. It cannot recover the original assay profiles, retrace
the selection of these lists or verify the joint uncertainty matrix.
Use the synthetic examples for a complete, unrestricted assay-level test.
The [independent Roper River check](research/README.md) rebuilds the range
comparison from the original public report.
