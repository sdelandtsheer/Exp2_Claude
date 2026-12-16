# Recovery report

| Run | Disposition | Reason |
|---|---|---|
| `runs/20261216T140011822112Z` | INCOMPLETE, kept as provenance | Program exit code 2, status BENCHMARK_ONLY. The benchmark stage completed (12 shared rows, ZFP42 present; 15,288 unambiguous pairs, 12 observed against 14.969 expected). Both annotation stages failed with `hsizes unavailable after retries` and `msizes unavailable after retries`. |

## Cause

A direct request for `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes` was refused by the
execution environment: `Tunnel connection failed: 403 Forbidden (agent proxy: no rule or network setting allows
this host)`. The host is not reachable from this environment; this says nothing about the resource or the
hypothesis. Inputs on `ftp.ebi.ac.uk` and `ftp.ncbi.nlm.nih.gov` were not reached by the program, which stops at
the first missing file of a species, so their reachability is unknown.

## Machine-actionable recovery

1. Allow outbound HTTPS to `hgdownload.soe.ucsc.edu`, `ftp.ebi.ac.uk`, `ftp.ncbi.nlm.nih.gov` and
   `www.ncbi.nlm.nih.gov` (the last is the program's fallback for GEO files).
2. Run `python run_exp2.py` again from the repository root. Files already in `cache/` are verified and reused.
3. Continue with `final/FROZEN_PLAN.md`.

No number from the reference execution in section 8 of the work order has been written into this run.
