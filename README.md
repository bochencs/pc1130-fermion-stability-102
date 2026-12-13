# PC-001130 · Stability of the 2+2 Fermi mixture

For every $\mu>0$ and $5/51\le m\le51/5$, the charge form is nonnegative
on the full charge domain. The quantitative bound is
$\operatorname{chargeForm}\ge(3/1000)I$, where $I$ is the residual after
double exchange. The infimum of `chargeForm` divided by `diagonalTerm` is
zero, so the distinction between these two weights is essential.

## Results

- [Unrestricted stability](Proof.md) extends the interval of Physics Commons
  issue #765 from $[1/7.18899,7.18899]$ to $[5/51,51/5]$ using 13 exact
  mass-band estimates and species interchange.
- [Internal odd sector](OddSector.md) proves positivity throughout the closed
  subsystem window. Oddness means simultaneous reversal of the two centered
  spectator momenta at fixed total momentum.
- [Spectral edges](SpectralEdges.md) proves that the relative double-exchange
  edges are $-1$ and $+1$ for every $m>0$. The combined exchange has relative
  infimum $-1$ on $[5/51,51/5]$.

The open case is the internal even sector with $\max(m,1/m)>51/5$ inside
the subsystem window. The arguments are mathematical proofs with an exact
arithmetic certificate, not a Lean formalization.

## Replay

Run from the package directory with Python 3.8 or later. No installation is
needed.

```sh
python3 -B -I -S verify_certificate.py
```

[The verifier](verify_certificate.py) reads [the frozen integer weights](witnesses.json)
beside the script. It recomputes both single-exchange bounds on every band
using only integers and rational numbers. The final two lines are:

```text
Maximum sum <= 0.996042405325051 < 997/1000 < 1
PASS: 13 bands; chargeForm >= (3/1000) I for 5/51 <= m <= 51/5
```

[Full stdout](proof_verification_output.txt) · [Certificate provenance and checks](log.md)
