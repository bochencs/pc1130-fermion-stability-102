# Internal odd charges on the closed subsystem window

**Theorem.** Under `InSubsystemStabilityWindow`, the charge form is
nonnegative on the internal odd sector, including the critical masses.
For $M=\max(m,1/m)\ge10$ in this window, the diagonal plus both singles
alone is nonnegative on all charges. We use the notation and angular
estimate of [Proof.md](Proof.md).

## Centering and parity

Disintegrate in total momentum $K=P+p+k$ of a charge. In each fiber subtract
$K/[2(1+m)]$ from each light momentum and $mK/[2(1+m)]$ from each heavy one
(subtract $K/2$ from a pair total). The new total is zero and the shift is
$\nu=\mu+|K|^2/[2(1+m)]$. These are translations in the independent fiber
variables: for example use $(K,p_2,k_2,p_1)$ and eliminate $k_1$. Denote
the centered charge by $X(p,k)$, suppressing $K$. Reflection
$(p,k)\mapsto(-p,-k)$ preserves the fiber form, so even and odd parts
are orthogonal for it. Here odd always means this simultaneous reflection,
not exchange of identical particles.

By species symmetry and the unrestricted theorem it suffices to consider
$m\ge10$. Divide all terms by $2\pi^2\eta$. The diagonal weight is

$$
D^2=\eta[p^2+k^2/m+(p+k)^2/(1+m)+\nu].
$$

The signed double is nonnegative on odd charges. Indeed in the centered
variables the two pair totals are opposite; the swap replaces the spectator
total $S$ by $-S$. Radial integration in each relative momentum against
$e^{-tq^2}$ maps an odd charge to an odd function of $S$ (substitute $-q$).
The Laplace representation in §1 therefore gives a negative square for the
unsigned double and a positive one for the signed double. On even charges
the signs are reversed.

## Sharp homogeneous bound for one single

In a triple fiber with coefficient $h$ ($f$ for the light swap, $\eta$ for
the heavy swap), write the normalized kernel as

$$
\frac{1}{2\pi^2}\frac{1}{u^2+w^2+2h u\cdot w+B^2},\qquad
D^2=(1-h^2)u^2+B^2.
$$

The positive sum $N_h$ of the magnitudes of its odd powers dominates its
negative part. The even and odd powers act on opposite parities in $u$.
The unweighted angular estimate and radial Schur integral of §3, now with
diagonal weight $|u|$ instead of $H$, give

$$
\begin{aligned}
N_h&\le\lambda(h)\sqrt{1-h^2}\,|u|,\\
\lambda(h)&=\frac{2}{\pi\sqrt{1-h^2}}
\sum_{j\ge0}\frac{a_j h^{2j+1}}{2j+3},\qquad
a_0=1,\quad \frac{a_{j+1}}{a_j}=\frac{2j+2}{2j+3}.
\end{aligned}
$$

These are quadratic form inequalities against multiplication operators.
Here drop $B^2$ only in the scalar radial majorants. To sum, the series
without the prefactor equals $(h-\sqrt{1-h^2}\arcsin h)/h^2$:
both satisfy $h(1-h^2)S'+(2-h^2)S=h$ and are analytic at zero.
Thus $\lambda(h)$ is exactly `threeBodyMassParameter` at $(1-h)/h$.
The window condition is $m>0$, $\lambda(f)\le1$ and $\lambda(\eta)\le1$;
the last inequality is the one at reciprocal mass $1/m$.

For the heavy swap, completing the square in $k$ gives
$u=k+m p/(2m+1)$ and $B^2=2m p^2/(2m+1)+\eta\nu$. Since
$\lambda(\eta)\le1$, after the heavy swap the diagonal still pays at least

$$
D-\sqrt{D^2-B^2}\ \ge\ B^2/(2D)\ \ge\ (10/21)p^2/D.
$$

## Paying for the light swap from that remainder

Fix $k$. Now $u=p+k/(m+2)$, $B^2=2k^2/(m+2)+\eta\nu$,
$h=f\le1/11$. Put $V=p^2/D$. We show $N_f\le(1/5)V$.

**Outer region.** On $|u|\ge B$, the shift has length at most
$B/\sqrt{2(m+2)}<B/4$, so $|p|\ge3|u|/4$ and $D^2\le2u^2$.
Hence $D\le(32/9)V$. From the series, using $a_j\le1$,
$\lambda(f)\le2f/[3\pi(1-f^2)^{3/2}]<1/40$. The restricted cost is
less than $V/10$.

**Inner region.** On $|u|<B$, bound the positive Gram kernel by integrating
its diagonal divided by $V$. The diagonal before division is

$$
\frac{1}{2\pi^2}\frac{2f u^2}{(2u^2+B^2)^2-4f^2u^4}
\le\frac{1}{2\pi^2}\frac{f}{4(1-f^2)B^2},
$$

since $(2u^2+B^2)^2\ge8u^2B^2$. Also $D\le\sqrt2 B$ and
$\int_{|u|<B}|p|^{-2}du\le4\pi B$ by layer cake (concentric balls
maximize overlap). The integral of the diagonal divided by $V$ is thus at
most $\sqrt2 f/[2\pi(1-f^2)]<1/10$. This bounds the restricted form by
$V/10$ by Cauchy–Schwarz on the integral of the Gram vectors against the
charge with weight $V$.

Splitting the charge at $B$ and bounding the squared norm of the sum of
the two Gram integrals by twice the sum proves the assertion. The remainder
after both singles is at least $(10/21-1/5)V=(29/105)V$. The argument does not divide
by a strict subsystem gap, so it includes the critical mass. Integrating
in $K$ completes the odd-sector result. In particular any counterexample
must have a negative **even** component in the unresolved bands, and must
involve the radial projection of that component in pair-relative momentum.
