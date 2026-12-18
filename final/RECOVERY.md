# Recovery report

| Run | Disposition | Reason |
|---|---|---|
| `runs/20261216T140011822112Z` | INCOMPLETE, kept as provenance | Program exit code 2, status BENCHMARK_ONLY. The benchmark stage completed (12 shared rows, ZFP42 present; 15,288 unambiguous pairs, 12 observed against 14.969 expected). Both annotation stages failed with `hsizes unavailable after retries` and `msizes unavailable after retries`. |

| `runs/20261218T105247384651Z` | INCOMPLETE, kept as provenance | After the download hosts were allowed, the human annotation stage completed. The mouse gene annotation (`mgtf`) failed with HTTP 502 twice. Status BENCHMARK_ONLY. |
| `runs/20261218T105416069059Z` | INCOMPLETE, kept as provenance | The one retry that the work order allows. `mgtf` failed again (connection reset, then HTTP 502). Status BENCHMARK_ONLY. |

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

## Second recovery (2026-12-18)

The failures of `mgtf` were transient transport errors (connection resets and HTTP 502 through the egress proxy),
not a refusal. The ten inputs that the program had not yet cached were then requested once each with `curl` from
the same source addresses that the program uses (`scratch/todo.json`), and each file was accepted only if its
SHA-256 equalled the digest pinned in the program (`REFERENCE_SHA256`): `mH3K27ac`, `mH3K4me1`, `mH3K4me3`,
`mrmsk`, `mgtf`, `h_external`, `m_external`, `chain9`, `hchain`, `mchain`. All ten matched. They were placed in
`cache/` under the program's internal names. The program verifies every cached file again and records its digest
in the run's `sources.json`; for these ten files that ledger has no `resolved` address because the program did
not download them itself. The twelve other inputs were downloaded by the program. No file differs from the
reference snapshot.
