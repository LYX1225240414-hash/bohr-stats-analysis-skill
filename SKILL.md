---
name: research-statistics-analyst
description: Run a defensible statistical analysis on a research table and interpret it. Use when a case ships data plus a question about group differences, associations or descriptive summaries, and expects assumption checks, a justified test choice, effect sizes with intervals, multiplicity control and a report that separates statistical significance from practical meaning. Standard library only, deterministic, no imputation.
---

# Research statistics analyst

One command turns a case bundle into an auditable analysis: assumption checks,
a stated reason for the test used, effect sizes with intervals, Holm-corrected
p values, and an interpretation that never claims proof.

## When to use / when not

Use it when the case asks whether groups differ, how large the difference is,
how certain the estimate is, or how variables are associated.

Not for: study design, sample-size planning, paper writing, figure styling,
database administration. Those are out of scope and running this pipeline there
only burns the budget.

## Resources

| Path | Purpose |
|---|---|
| `scripts/stats_pipeline.py` | the whole analysis, Python 3.8+, standard library only |
| `example/case_sample.json` | UCI Iris subset with one missing cell and one duplicate row, illustrative only |

## Invocation

```bash
python3 /skills/weekly-skill/scripts/stats_pipeline.py --input /input/case.json --out /app/output
```

Flags: `--group <column>` to force the grouping factor when several candidate
categorical columns exist. Exit codes: `0` ok, `2` no input found. A partial run
still writes `result.json` with the reason.

Paths the harness uses: the Skill is installed at `/skills/weekly-skill`; the case
arrives as `/input/case.json` (its `task.md` states the question); scratch work
belongs in `/app/work`; every deliverable is written under `/app/output`, where
`result.json` is the machine-readable one the evaluator reads.

Runtime is fractions of a second; there is no clock, no random seed and no
network access, so repeated runs are byte-identical.

## Input contract

The case payload is read as a whole and the data source is discovered:

| Source | How it is found |
|---|---|
| JSON record lists | any list of objects whose key path is not under `rules/qc/check/dictionary/schema/field/contract` |
| inline CSV/TSV text | a string value with at least two lines and a consistent delimiter |
| CSV files | a path string that exists relative to the case file |
| SQLite databases | a path string ending in `.db/.sqlite/.sqlite3`; every non-system table becomes a frame |

Column typing: a column is **numeric** when at least 90% of its non-blank values
parse as numbers and it has more than two distinct values; it is **categorical**
when it has 2–20 distinct values and mostly non-numeric content. Anything else
(IDs, free text) is left out of the statistics and its exclusion is implied by
the column list in `stats.json`.

## Output contract

| File | Contents |
|---|---|
| `stats.json` | per frame: `n_rows`, `columns`, `group_fields`, `descriptives[]`, `tests[]`, `correlations[]`; plus `dedup`, `multiple_comparison`, `guardrails` |
| `report.md` | descriptives table, group-comparison table, method-sensitivity table, correlation table, one interpretation line per comparison, reading notes |
| `result.json` | `case_id`, `status`, `contract_source`, `contract_fields`, `outputs`, `summary`, `sensitivity`, `sources`, `uncertainty`, `change_log`, `reconciliation` |
| `run_log.json` | input fingerprint and detected frames |

`result.json.outputs` carries one entry per field in the case `output_contract`.
When no contract is declared, the fallback names are `analysis_results /
report / methods / status` and `contract_source` reads `fallback`.

Every written file is UTF-8 and strict JSON: a value that is not finite is
written as `null` (never as `NaN`), so `jq`, `JSON.parse` and any strict parser
can read the products without repair.

### What each statistic means

- `descriptives[]`: `n`, `n_missing`, `mean`, `sd` (n-1), `median`, `q1`, `q3`,
  `iqr`, `min`, `max`, `se`, `ci95_mean` (t interval), `skewness`,
  `kurtosis_excess`, `cv_pct`. Missing values are excluded pairwise and counted;
  nothing is imputed.
- `tests[]`: `assumptions` (D'Agostino-Pearson K² per group, Brown-Forsythe
  variance test), `method_reason`, `result` (statistic, df, p, estimate, CI),
  `effect_size` (Hedges g with interval), `interpretation` (never empty: mean
  difference with interval for parametric results, median and rank-biserial for
  rank-based ones), `sensitivity`
  (`primary_method`, `p_primary`, `alternative_method`, `alternative_family`,
  `p_value`, `same_decision`, `note`, `fragile` when the decision flips), and
  after correction `p_holm` / `significant_after_holm`.
- `correlations[]`: Pearson `r`, Fisher-z interval, `p_value`, `p_holm`, `r_squared`.
- `dedup`: how many exact duplicate rows were removed and the rule used.
- `multiple_comparison`: Holm across every test and correlation in the run.
- `sensitivity` (top level of `result.json`): `comparisons_checked`,
  `decision_flips`, `flips[]` (frame, outcome, grouping, both methods and both
  p values), `rule`, `alpha`. Each comparison is re-run with the test family it
  did not use — rank-based vs parametric in both directions; `same_decision` is
  true only when both families agree on the alpha=0.05 verdict.

## Test selection rule (this is the point of the skill)

```
2 groups
  normality rejected (K² p<0.05) or n<8 in a group -> Mann-Whitney U (+ rank-biserial)
  variances unequal (Brown-Forsythe p<0.05)        -> Welch t
  otherwise                                        -> pooled-variance t
3+ groups
  any group rejects normality                      -> Kruskal-Wallis (+ epsilon²)
  otherwise                                        -> Welch ANOVA (+ eta²)
assumption not testable (too few values)           -> parametric test is run but the
                                                      report states the assumption is untested
```

A parametric test is never applied silently to skewed small samples: the
assumption block is written into `stats.json` and into the interpretation line.

## Interpretation rules (enforced in the generated text)

1. A p value is `P(data this extreme | null)`, never `P(null is true)`.
   The words "prove" and "confirm" do not appear.
2. Every comparison carries an effect size and a 95% interval. Significance
   without an effect size is not reported as a finding.
3. A non-significant result is reported as "no evidence of a difference", not as
   evidence of equivalence.
4. An interval containing zero next to a significant test is called out as
   fragile.
5. If normality or variance homogeneity could not be tested, the report says the
   assumption is untested rather than assumed.
6. Omnibus tests say explicitly that they do not identify which pairs differ and
   that no post-hoc contrasts were run.
7. Correlations are described as associations, never as effects.
8. Every comparison is re-run with the other test family. If the two families
   disagree at alpha=0.05, the result is written as fragile and the flip is
   listed in `result.json.sensitivity.flips` and in `uncertainty`; the
   significance claim is never kept without that check.

## Failure handling

| Symptom | Action |
|---|---|
| exit 2, no case.json | locate the real input under `/input` and pass it with `--input` |
| `frames` empty | the data is probably in a file the payload only names; check the path strings and pass the file itself with `--input` |
| no grouping column detected | re-run with `--group <column>`; the column list is in `stats.json` |
| a numeric column is missing from descriptives | its values did not parse at 90% or it has ≤2 distinct values; report that limit instead of coercing text |
| `reconciliation.ok` false | do not present the report; the mismatch list names the field whose printed n disagrees with `stats.json`, or the sensitivity row that could not be re-read |
| `reconciliation.sensitivity_checked` < `sensitivity.comparisons_checked` | a comparison's robustness row is missing from the report; regenerate rather than hand-edit the table |
| groups with fewer than 2 usable values | that comparison is skipped rather than computed on a degenerate sample |

## Minimal example

```bash
python3 scripts/stats_pipeline.py --input example/case_sample.json --out /tmp/demo
# frames=1 rows=45 descriptives=4 tests=4 corr=6 reconcile=ok status=ok
```

In that sample one duplicate row is removed (46→45, so n is not inflated), the
missing petal length is excluded and counted (n=44), `petal_width_cm` switches to
Kruskal-Wallis because normality is rejected, and `sepal_width_cm` vs
`petal_width_cm` moves from p=0.026 to p=0.053 after Holm correction — reported as
no evidence of an association rather than as a finding. All four group
comparisons are re-run with the other test family and stay stable
(`sensitivity.comparisons_checked=4`, `decision_flips=0`). Output shown is
illustrative and is not a formal case result.

## Limits

- D'Agostino-Pearson needs at least 8 values; smaller groups fall through to
  "assumption untested" rather than a fabricated test.
- Exact duplicate rows are removed; partly similar rows are kept, because dropping
  them would silently change n on a judgement call.
- No post-hoc pairwise contrasts and no regression or mixed models: this skill
  covers description, two-group and multi-group comparison, and association.
- Skewed data is handled by rank tests, not by transformation, so estimates stay
  on the original scale.
