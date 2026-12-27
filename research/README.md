# Reproducing the public historical study

Run commands from the repository root. This workflow is separate from
the exact planner. It measures what happens when historical split assays
replace parent contributions, including cases where the measurements
contradict the parent interval total. Only selected intervals had complete
fine assays. Comparisons are descriptive, conditional on coverage and
potentially affected by differences in sampling, selection and analysis.

## Data and execution

The input is the Northern Territory Geological Survey
[DIP001 release](https://geoscience.nt.gov.au/gemis/ntgsjspui/handle/1/94622)
dated 31 August 2026. The [pinned drillhole ZIP](https://geoscience.nt.gov.au/gemis/server/api/core/bitstreams/b7d91e78-71d8-440d-8c6e-54a66d85d4f2/content)
is 1,069,757,473 bytes. Three company attachments provide a targeted audit.
DIP001 is attributed to the Northern Territory of Australia (Northern Territory Geological Survey)
and licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The workflow filters elements, converts units, pairs nested intervals and
derives comparison statistics. This attribution and licence apply to DIP001
only. Each original company report and its attachments have separate rights
and use conditions. Consult the provider before reproducing their content.
The software licence conveys no rights to the external records.

| Report | Download | Offline filename |
|---|---|---|
| [CR2004-0146](https://geoscience.nt.gov.au/web/handle/1/83849) | [Attachment](https://geoscience.nt.gov.au/web/bitstreams/728769ab-7460-4e50-a6af-292dfbc986d0/download) | CR2004-0146-append.bin |
| [CR2006-0326](https://geoscience.nt.gov.au/web/handle/1/85445) | [Attachment](https://geoscience.nt.gov.au/web/bitstreams/aef3d7fd-cfab-4ec6-8d54-da42e28f0191/download) | CR2006-0326-append.bin |
| [CR2007-0294](https://geoscience.nt.gov.au/web/handle/1/74034) | [Attachment](https://geoscience.nt.gov.au/web/bitstreams/406a4092-596c-4995-9f5e-6d4c68b9e35a/download) | CR2007-0294-append.bin |

The automatic route needs Python with the study dependencies, curl on PATH,
internet access and a server supporting HTTP byte ranges. Allow at least
3 GB of free working space. Select a fresh output directory. Existing results
there may be overwritten. Keep Python assertions enabled.

```sh
python -m pip install -r requirements.txt
python reproduce.py --download --output results
```

The downloader retrieves about 168 MB of the fixed archive and creates a
sparse ZIP for just the requested tables. It is unsuitable for other files.
If byte ranges are unavailable, download the complete release and the three
attachments linked above. Use their listed filenames in one directory.
The following command uses only local files.

```sh
python reproduce.py --zip data/drillholes.zip --attachments data --output results
```

The ZIP filename is arbitrary. Leaving out `--attachments` enables downloads
of the three small files. ZIP members are read with CRC checks. The release
is pinned by hashing the concatenation of selected filenames and their
uncompressed contents in archive order. The three archive hashes are in
[field.py](field.py). Corruption or release changes stop the corresponding
checks. The [reference CSV digests](expected_hashes.json) use SHA-256 after
normalizing line endings. The script prints any mismatches. CSV formatting
or dependency changes can also affect those digests.

## Screening and units

1. [nt_raw.py](nt_raw.py) reads 2,138 geochemical tables with 20,639,132
   raw rows. [match.py](match.py) requires exact support agreement on a
   0.000001 m integer grid and one unique tiling by two to five equal
   subintervals. Alternative unequal tilings, duplicate supports, repeated
   identifiers or references, ambiguous collars and overlapping parent
   matches are excluded. The hole reference and total depth are checked.
   A matching collar report ID is an additional sensitivity restriction.
2. The primary comparisons use Au 1 g/t, Cu 0.30% and Fe 30%. Recognized
   units are PPM, PPB and PCT. A qualified reading below a detection limit
   is bounded between zero and that limit. Outcomes distinguish a certain
   hit, a certain miss and unresolved censoring. Values are floating point
   for the historical analysis. The exact planner has separate arithmetic.
3. [field.py](field.py) matches sample references, hole, depths and grades
   to the original tables. The marked subset also requires different
   submission codes and report-specific resplit or composite markers.
   Markers can refer to a parent in one report and a child in another.
   Generic database method codes cannot establish analyte-specific laboratory
   equivalence. For example, the first report describes an acid digest for
   base metals and a separate gold assay method.
4. [chains.py](chains.py) retains consecutive records with one-metre child
   supports. For each eligible chain it considers integer-metre starts and
   one to five adjacent windows, prioritizing fewer windows, then the
   greatest joint bound, then a shallower start. A multi-window decision
   is followed by opening internal parents under the median rule.
   A replacement may violate the parent total. The replay records such
   conflicts and can stop without a decision. It does not silently
   rescale the measured children.
5. [offsets.py](offsets.py) keeps one minimal multi-window task per eligible
   start. Windows and tasks may overlap. [confirm.py](confirm.py) credits
   only measured contributions, opening whole parents until verification
   or exhaustion. It compares a boundary-first order with an order based
   on the uniform coarse estimate. Neither receives free child observations.
   [stability.py](stability.py) examines report-level heterogeneity.

## Reference outputs

| Output | Interpretation or expected count |
|---|---|
| screen.csv | 1,844 Au, 1,364 Cu and 703 Fe pairs, 3,911 in total |
| attachment_audit.csv | 445 attachment matches and 415 marked pairs over the three reports |
| paired_by_threshold.csv | At primary thresholds, 229 Au, 203 Cu and 39 Fe parent positives. Of these, 35, 1 and 4 respectively have all fine grades below the threshold. |
| by_report.csv, pair_index.csv | Report summaries and a local trace of sample references and paired bounds |
| deflation.csv, drop_report.csv | Proportional parent downshift and leave-one-report-out summaries |
| chain_summary.csv, chain_tasks.csv | For 5 m, 154 Au, 130 Cu and 62 Fe chains. Two primary multi-window tasks, one Cu and one Fe. |
| worked_examples.csv | Four window rows from the two selected tasks. Both selected positions meet the threshold, but their measured means fall below the updated conditional bounds. |
| shift_summary.csv, shift_tasks.csv | 78 overlapping multi-window tasks from alternative starts. Of these, 68 contain an observed qualifying window. |
| confirmation_tasks.csv, confirmation_cost.csv | Boundary-first versus uniform-order parent counts, split by element and scope. The all-record offset totals are 141 and 147, with 68 verified in each order. |

For the two Au reversals in the marked Malbec subset, filter
`pair_index.csv` on `ar=CR2007-0294`, `element=AU`,
`provenance=marked`, `minK>0` and `definite_fail=1`.
The aggregate screens and sensitivity subsets are nested. Do not add the
marked counts to all-record counts. The four primary historical examples
are read from external records when the workflow runs. No third-party
sample rows or private field files are shipped with the software.

## Standalone Roper River check

[roper.py](roper.py) rebuilds nested Fe comparisons directly from the
[Roper River EL24101 operator report CR2011-0704](https://geoscience.nt.gov.au/web/handle/1/88609)
by Sherwin Iron. Its only input is the operator's
[Data.zip attachment](https://geoscience.nt.gov.au/web/bitstreams/5ede6845-4c47-43c3-90f2-1d05cd4279bf/download).
The operator's terms apply separately from the DIP001 licence. This
independent reconstruction uses the Python standard library and optionally
curl for retrieval. It requires no intermediate database export or figure
archive. Choose either command below.

```sh
python research/roper.py --download --output results/roper
python research/roper.py --zip data/Data.zip --output results/roper
```

The script verifies the ZIP digest and member CRCs, reads the original
collar, assay and lithology tables, and pairs a COMP interval with a unique
tiling of two to five equal CHIPS intervals from the same hole. All retained
children are one metre long, with sample IDs distinct from the parent
and a different batch. The populated Fe column determines the analytical
method, laboratory and unit. Values in ppm are divided by 10,000.

- `roper_pairs.csv` provides one plotting row per pair. Use `hole`,
  `parent_id`, `from_m` and `to_m` to locate the interval. The `parent`,
  `fine_min`, `fine_max`, `fine_mean` and pipe-delimited `fine_values`
  fields are Fe percentages. Plot the parent against the closed range
  from `fine_min` to `fine_max`. A positive `excess_pp` gives the distance
  outside this range in percentage points. `outside` flags that event.
- `roper_summary.csv` reports 77 pairs from 45 holes, including 241 child
  samples and 13 parent values outside the child range. Of 24 pairs sharing
  method and laboratory codes, nine also have continuous, gap-free coverage
  by a single nonempty primary lithology code (`strict=1`). Two of these
  nine fall outside the child range, by at most 2.98 percentage points.
  This statistic is distinct from a 30% cutoff reversal. Only one of the
  77 parents reaches 30% while all its children remain below 30%, and
  that case lies outside the strict subset.

The two tables are generated locally. This script is separate from the
14-table checksum set above. It ships no measured sample records.

## First-split compatibility

After the public replay, run `python research/compatibility.py results`.
The distance between the reported parent-grade interval and the interval
of possible means of its finer pieces is zero for compatible records.
A conservative numerical tolerance of 1e-8 grade units accommodates CSV
rounding. Both primary multi-window tasks and all 78 shifted tasks had
positive gaps. The latter involve 50 distinct parent-element pairs. The
optional check writes two additional local CSV files outside the reference
checksum set. Its 10% screen refers to the research cutoff, not an assay
precision specification.
