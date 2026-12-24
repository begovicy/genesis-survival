# Verification contract

The test suite checks the following requirements. The reference implementation in
test_reference.py recomputes risk sets directly and uses exact rational arithmetic,
rather than the production grouped floating-point recurrence.

| Requirement | Evidence |
| --- | --- |
| Event/censor tie semantics; risk set accounting | 500 seeded synthetic cohorts compared to a rational oracle |
| Survival and Greenwood variance | Per-time comparison against exact arithmetic |
| Median at the 0.5 crossing | Rational oracle and 150 even-sized uncensored cohorts |
| Restricted mean | Exact piecewise integration on the oracle curve |
| Invalid or oversized CSV | Malformed record and bounded-read tests |
| Input provenance | CLI integration test comparing the report digest to the exact bytes parsed |

Survival is computed in double precision. For median classification, a value within
1e-12 of 0.5 is treated as 0.5 to avoid roundoff moving a crossing to a later time.
The convention can classify a genuine crossing within that tolerance as a tie.

The CLI reads one bounded byte snapshot, parses those same bytes, and hashes them.
This does not establish file authenticity or a filesystem-level atomic snapshot.
The snapshot may contain sensitive data; only public or fabricated examples belong in
public reports.

Method reference: [lifelines KaplanMeierFitter documentation](https://lifelines.readthedocs.io/en/stable/fitters/univariate/KaplanMeierFitter.html).
The rational oracle is a separate implementation in this repository, not an external
library comparison or independent expert review. No clinical validation is claimed.
