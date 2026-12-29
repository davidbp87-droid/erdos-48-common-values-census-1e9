# Erdős Problem #48 — exact argument-bounded common-value census to 10^9

**Partial finite result. Not a complete solution, no prize eligibility.**
Problem #48 asks whether there are infinitely many integers n, m with
φ(n) = σ(m). It was proved by Ford–Luca–Pomerance (2010); no prize is
listed for #48 on the Erdős Problem a Day board (checked 2026-12-29,
status PROVED (Lean)). This package is exact finite data only.

## Claim
For D = 10^6, 10^7, 10^8, 10^9, with arguments a, b ≤ D (argument-bounded,
**not** the value-bounded counting of Ford–Pollack), exact values of:
distinct φ(a); distinct σ(b) ≤ D; distinct common values; number of pairs
(a,b), a,b ≤ D, with φ(a) = σ(b); counts of a (resp. b) whose φ(a)
(resp. σ(b) ≤ D) is a common value; maximum multiplicities; largest common
value; Σφ and Σσ. Full table in `results.json`. Headline D = 10^9:

- distinct φ(a), a ≤ 10^9: **127,008,756**
- distinct σ(b) ≤ 10^9, b ≤ 10^9: **146,622,886**
- distinct common values: **63,270,435**
- pairs (a,b), a,b ≤ 10^9, φ(a) = σ(b): **218,455,995,614**
- a with common φ(a): 848,899,343; b with common σ(b) ≤ 10^9: 549,974,089
- max φ-multiplicity 30,742 (value 239,500,800);
  max σ-multiplicity (values ≤ 10^9) 20,571 (value 958,003,200)
- largest common value ≤ 10^9: 999,999,936
- Σ_{a≤10^9} φ(a) = 303,963,551,173,008,414
- Σ_{b≤10^9} σ(b) = 822,467,034,112,360,628
- max σ(b) = 5,079,674,880 at b = 994,593,600 (exceeds 2^32; σ is
  accumulated in uint64 and capped at 0 in the record file when > N,
  which cannot affect common values ≤ N)

Note on the σ side: σ(b) ≤ D with b > 1 implies b < D, so
distinct σ(b) ≤ D here equals the value-bounded V_σ(D) of Ford–Pollack
Table 1, and indeed matches it at all four decades
(189,511 / 1,717,659 / 15,784,779 / 146,622,886) — an external check.
The φ side is genuinely argument-truncated: Ford–Pollack's value-bounded
V_φ(10^9) = 139,847,903 and common count 69,091,721 are larger, because
φ(a) ≤ 10^9 also occurs for a > 10^9. No extension of their table is claimed.

## Method
`census.c`: segmented prime-factorisation sieve (blocks of 2^20,
checkpointed, resumable; records φ(a) and min(σ(a), cap) per argument),
then exact frequency analysis in value blocks of 10^8 (distribution pass
for D = 10^9). Run with `nice -n 10`.
Full run: `./census 1000000000 data.bin ckpt.txt` (regenerates
`results.json`; data file ≈ 8 GB, not included).
Quick check: `./run.sh` (10^7, plus verifiers).

## Verification
- `verify2.c`: independent second implementation (classic non-segmented
  sieves: φ by prime marking, σ by divisor marking) agrees exactly at
  D = 10^7 on every statistic (`verify2.log`).
- `verify.py`: definition-level brute force at D = 2000, two negative
  controls (mutating one φ or σ value changes the statistics),
  consistency checks, Σσ closed form at D ≤ 10^7, and the Ford–Pollack
  V_σ decade values (`verify.log`).
- Adversarial catch during the run: an initial uint32 σ accumulator
  overflowed (max σ > 2^32) and produced a distinct-σ count 305 above
  Ford–Pollack's; this was detected by that external comparison, fixed
  with uint64 σ, and the census rerun. Final count matches exactly.
- Clean-copy run of `./run.sh` from a fresh copy: PASS.

## Novelty check (2026-12-29, before computing and before publishing)
EPAD board/submissions, OEIS (term searches for the decade sequences and
headline values: no results; no sequence for this argument-bounded census
located, hence no b-file/Links to read), Zenodo and DataCite APIs
(no hits for Erdős #48 φ/σ), teorth/erdosproblems, and December-2026
claims (none located for #48; #49 and #284 were discarded as crowded by
Dec-2026 claims). Ford–Pollack's value-bounded table to 10^9 is cited
above and not duplicated. A negative search is not a priority claim.

## References
- K. Ford, F. Luca, C. Pomerance, Common values of the arithmetic
  functions φ and σ, Bull. London Math. Soc. 42 (2010).
- K. Ford, P. Pollack, On common values of φ(n) and σ(m), II,
  Algebra & Number Theory 6 (2012), Table 1.
- T. F. Bloom, Erdős Problem #48, erdosproblems.com/48.

## Disclosure
Signed David Balsa <davidbp87@gmail.com>, with his consent.
Produced by Muse (Meta) Spark 1.3; David authorised the submission and
did not check the mathematics personally. No peer review.
