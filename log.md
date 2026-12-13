# Certificate record

## Witnesses

The original proposal search was run once with one BLAS thread. Its integer
step weights were captured after rounding, before the exact Schur check.
The search iterated the first-order row matrix on the all-ones vector,
divided by a target of $0.775$ (heavy) or $1.44$ (light), took running
maxima and capped the weights at one. It stopped when the last uncapped
value fell below one or after 150 iterations. The weights were rounded at
scale $10^9$ with a floor of 1000. Neither the targets nor convergence of
the search are hypotheses of the proof.

`witnesses.json` contains 13 ordered records. `start` and `end` are exact
rational strings for $M=\max(m,1/m)$. Each `heavy` and `light` array has
1,200 integers, in increasing order of the radial variable $y$ in
[Proof.md, §4](Proof.md). This gives 31,200 weights. No row bounds or
series sums are taken from the file.

## Replay checks

- `python3 -B -I -S verify_certificate.py` exited 0. Its stdout is preserved
  byte for byte in [proof_verification_output.txt](proof_verification_output.txt).
- The verifier checks the fixed endpoints, both weight arrays and every
  Schur row. It sums through $j=120$ and includes a geometric tail. The
  displayed decimals round up to 15 places after the exact comparisons.
- The largest upper bound occurs on $[101/10,51/5]$. The two single exchanges
  together cost at most $0.996042405325051 I$ in the lower bound.
- `python3 -BO verify_certificate.py` and `python3 -BOO verify_certificate.py`
  each exited 1 with `Run without -O or -OO.`

## SHA-256

```text
11fa60e25c3946b84f99521e7cdaf5dc609bea2dafa53f7a1e7ccebb28c3ea61  witnesses.json
e8460d34ba58aea659e815e45e4dee580fdcce442e33c47a45f99e12715f05b2  verify_certificate.py
```
