# Exp 2 — Do trophoblast genes repeatedly acquire ERV-associated regulatory activity?

Exploratory reanalysis of public data, carried out from the work order in `AGENTS.md` (protocol 1.1).

**Result in one paragraph.** In human and mouse trophoblast stem cells, orthologous genes share an ERV fragment with
enhancer-like chromatin within 50 kb more often than opportunity predicts (254 of 9,678 pairs against 216.7 expected;
conditional odds ratio 1.62, 95% interval 1.29–2.02). The association is regional: matched nonrepeat positions a few
kilobases away show a similar excess, the test for ERV specificity did not discriminate (+1.72 per 1,000 pairs,
−0.11 to 3.56), and the ancestry of the elements is unresolved. See `final/REPORT.md`.

## Where things are

| Path | Content |
|---|---|
| `AGENTS.md` | the work order; `run_exp2.py` is its executable appendix, extracted unchanged |
| `runs/` | executions of the core program; `runs/20261218T105819740430Z` is the analysed run |
| `audit/` | the work order's validation program and its outputs; exact rerun; offline failure test |
| `agent/` | additional analyses (replication, nulls, covariates, ancestry, synthesis, figures, report) |
| `tests/` | fixtures for the shared routines and the ancestry caller (`python -m pytest tests`) |
| `final/` | report, manuscript (Markdown and PDF), supplement, gates, claim ledger, provenance, limitations, critical review, frozen plans, figures with source tables, result tables, logs, literature records |
| `cache/`, `cache_ext/` | downloaded inputs (not in version control; addresses and digests in `final/provenance.tsv`) |

"Run directory" in the work order is read as this project directory: the additional scripts live in `agent/` and not
inside the sealed run folder, whose files are covered by an integrity ledger.

## Reproducing

```
python run_exp2.py                 # needs the inputs listed in final/provenance.tsv, or network access to fetch them
python audit/20261218_validation/validation.py
python agent/replicate.py && python agent/covariates.py && python agent/ancestry.py && python agent/nulls.py 1000
python agent/synthesis.py && python agent/report.py && python agent/build_pdf.py
```

Core program: Python 3.10+ standard library. Other scripts: NumPy, pandas, SciPy, matplotlib, py2bit, pyBigWig
(versions in `final/environment.json`). Seeds: 260616 and 20261216.

## Status

Exploratory. Not preregistered, not peer reviewed, not submitted anywhere. No author, funding or competing-interest
declaration is made.
