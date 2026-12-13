# PC-001130: stability through mass ratio 51/5

**Theorem.** For $5/51\le m\le51/5$, $\mu>0$ and every charge in
`InChargeDomain`, the form of `Challenge.lean` satisfies

$$
\mathcal Q=\operatorname{chargeForm}\ \ge\ \frac{3}{1000} I\ \ge\ 0.
$$

Here $I$ is the residual form in §1. It is positive on every nonzero charge,
but it is not the full diagonal. [The sharp spectral edges](SpectralEdges.md)
show why no positive uniform multiple of the diagonal can replace it.

Physics Commons issue #765 proved stability on $[1/7.18899,7.18899]$.
We retain its pair and triple coordinates and odd-power expansion. The new
estimate keeps a variable weight after double exchange, then uses a separate
radial Schur weight for each mass band and species. Section 4 gives the exact
finite inequalities checked by [the verifier](verify_certificate.py).

## 1. Pair variables and sign

Write $X=\xi$, $\eta=m/(1+m)$, $f=1/(1+m)$ and $g=\sqrt{f(1-f)}$.
All momenta are in $\mathbb R^3$ with Lebesgue measure; vector squares denote
squared norms. The charge domain consists of measurable complex $X(P,p,k)$
with $\int\sqrt{1+P^2+p^2+k^2}\,|X|^2<\infty$, modulo null sets. Put

$$
X_{ij}=X(p_i+k_j,p_{3-i},k_{3-j}),\qquad
h_0=p_1^2+p_2^2+(k_1^2+k_2^2)/m.
$$

Write $T_p,T_k,U$ for the integrals of
$\operatorname{Re}(\overline{X_{11}}X_{ij})/(h_0+\mu)$ over all four
momenta for $ij=21,12,22$, respectively. Thus the combined exchange is
$\mathcal E=T_p+T_k-U$ and $\mathcal Q=\mathcal D+\mathcal E$, where
$\mathcal D$ is `diagonalTerm`. The word *unsigned* for $U$ means before
the minus sign, not an absolute value.

Set $P_i=p_i+k_i$ and $q_i=p_i-fP_i$. Each inverse map has scalar rows
$(f,1)$ and $(\eta,-1)$, so the absolute Jacobian is one. Define

$$
\begin{aligned}
2L^2&=g^2(P_1^2+P_2^2)+\eta\mu, &D(q)^2&=q^2+2L^2,\\
Y(P_1,P_2,q)&=X(P_1,fP_2+q,\eta P_2-q).
\end{aligned}
$$

Then $\eta(h_0+\mu)=q_1^2+q_2^2+2L^2$ and
$\mathcal D=2\pi^2\eta\int D|Y|^2\,dP_1\,dP_2\,dq$. The form $U$ pairs
$Y(P_1,P_2,q_2)$ with $Y(P_2,P_1,q_1)$ against
$\eta/(q_1^2+q_2^2+2L^2)$. Writing the reciprocal as a Laplace integral
gives a pair-total swap times a positive Gram kernel of radial Gaussians.
Hence $-U$ is nonpositive on the symmetric pair-total sector, nonnegative
on the antisymmetric sector, and zero on charges of zero angular mean in $q$.

Take $a=19/50$. Bound the product in absolute value by the half sum of
squares with reciprocal ratios, giving the first square ratio
$(q_2^2+a^2L^2)/(q_1^2+a^2L^2)$. Both terms integrate equally. By polar
integration and partial fractions,
$\int d^3u/[(u^2+s^2)(u^2+t^2)]=2\pi^2/(s+t)$ for $s,t>0$.
Hence diagonal plus signed double exchange is at least

$$
\begin{aligned}
\mathcal D-|U|&\ge I=2\pi^2\eta\int H|Y|^2\,dP_1\,dP_2\,dq,\\
H&=D-\frac{q^2+a^2L^2}{D+aL}=L\frac{aD+(2-a^2)L}{D+aL}\\
 &=aL+\frac{2(1-a^2)L^2}{D+aL}.
\end{aligned}
$$

The same bound holds with the absolute value inside the integral for $U$.
In particular $aL\le H\le D$. The choice $a=1$ in issue #765 gives just
$L$; the second term here enhances the weight for small $|q|/L$.
Both species see the same $H$: exchanging species with
$(m,\mu)\mapsto(1/m,m\mu)$ reverses $q$, leaves $D,L$ unchanged and
divides all terms by $m$ after relabeling.

## 2. One single exchange

For the $p$ swap put $P=p_1+p_2+k_1$, $k=k_2$, $u_i=p_i-P/(2+m)$,
$v=k/2-mP/[2(2+m)]$, $A=|v|$, $b^2=|P+k|^2/4+(1+m)\mu/2$.
These triple coordinates $(P,k,u_1,u_2)$ have absolute Jacobian one. Set
$c=2f(1+f)$, $e=2g^2$. By substitution the charge factors are the values of
$Z(u)=X((1+m)P/(2+m)-u,P/(2+m)+u,k)$ at $u_2,u_1$, and

$$
\begin{aligned}
\eta(h_0+\mu)&=u_1^2+u_2^2+2f u_1\cdot u_2+cA^2+eb^2,\\
L^2&=g^2(|u+v|^2+b^2),\qquad D^2=(1-f^2)u^2+cA^2+eb^2.
\end{aligned}
$$

The last identity also follows by minimizing over the other $u_i$.
As $b^2$ increases, $D^2-2L^2=q^2$ stays fixed. Since $D'=2L/D$ at fixed
$q$, both $L$ and $L^2/(D+aL)$ increase with $L$. Thus $b=0$ gives an
upper bound for $1/H$.

Expand the denominator in powers of $-2fu_1\cdot u_2$ about
$S=u_1^2+u_2^2+cA^2+eb^2$. The absolute ratio is at most $f<1$.
Each kernel $(u_1\cdot u_2)^n/S^{n+1}$ is positive semidefinite by the
Laplace integral with measure $t^n dt/n!$ and tensor vectors $u^{\otimes n}$.
Thus we can discard even orders for a lower bound.

For absolute convergence put $d(u)=|u+v|^{-1/2}$. After moving $\sqrt H$
to the charges, the absolute kernel series without the factor $\eta$ is
bounded by $d(u)d(w)/[ag(1-f)(u^2+w^2)]$, since $H\ge ag|u+v|$.
For the kernel $d(u)d(w)/(u^2+w^2)$ the Schur weight $d(u)/|u|$ gives
the following row ratio at $r=|u|$:

$$
4\pi r\int_0^\infty\frac{t\,dt}{(r^2+t^2)\max(t,A)}
\le 4\pi r\int_0^\infty\frac{dt}{r^2+t^2}=2\pi^2.
$$

Here the spherical mean of $|t\omega+v|^{-1}$ is $1/\max(t,A)$ by direct
integration in the cosine. Consequently $|T_p|\le I/[ag(1-f)]$;
interchanging species gives $|T_k|\le I/(agf)$. These absolute majorants
and §1 justify termwise integration and extension from bounded charges of
compact support by density. The changes of variables apply first to
nonnegative majorants, so null singularities do not affect the argument.

## 3. Angular and radial reduction

Use probability surface measure $d\sigma$ and let $r=|u|$, $x=A/r$.
With $t$ the cosine relative to $v$, write

$$
\begin{aligned}
d_x&=\sqrt{1+2xt+x^2}, & E^2&=1+1/f+2(1+f)x^2/(1-f),\\
F(E,d)&=\frac{E+ad}{aE+(2-a^2)d}, & W&=F(E,d_x)/d_x.
\end{aligned}
$$

At $b=0$ we have $L=grd_x$ and $D=grE$, so in general $gr/H\le W$.
For odd $n$ introduce the angular Gram norm

$$
B_n(x)=(n+2)\left\|\int W\,|\omega^{\otimes n}\rangle
\langle\omega^{\otimes n}|\,d\sigma(\omega)\right\|.
$$

With $W=1$ this normalized value is one. Indeed the nonzero spectrum before
normalization is that of $(\omega\cdot\nu)^n$ on the sphere. Decompose by
the three coordinate reflections. Surviving sectors are odd in at least one
coordinate. Fold in that coordinate onto the positive hemisphere: the
difference kernel is nonnegative by monotonicity of the odd power, and the
positive coordinate function is an eigenfunction of eigenvalue $1/(n+2)$
by rotational symmetry and integration. Schur's inequality proves the bound.

In flat radial measure $dr$, the unitary polar map multiplies by
$\sqrt{4\pi}r$. The angular map from a scalar function to its integral
against $\omega^{\otimes n}/\sqrt H$ has squared norm at most
$B_n(A/r)/[gr(n+2)]$ by taking the product with its adjoint. Applying
Cauchy–Schwarz to the two tensor outputs and dropping $eb^2$ from the
denominator bounds the magnitude of the negative contribution of order
$n=2j+1$ relative to $I$ by the norm of the nonnegative radial kernel

$$
\frac{(2f)^n}{2\pi^2 g}\frac{4\pi}{n+2}
\frac{(rs)^{n+1/2}\sqrt{B_n(A/r)B_n(A/s)}}{(r^2+s^2+cA^2)^{n+1}}.
$$

For a symmetric nonnegative kernel the norm is bounded by the supremum of
the row integral against a positive weight divided by that weight (weighted
AM–GM). Use weight $[rB_n(A/r)]^{-1/2}w(r^2/A^2)$. For $w=1$ this gives

$$
C_j\sup_x\frac{B_n(x)}{(1+cx^2)^{j+1}},\qquad
C_0=\frac{2}{3\pi}\sqrt{\frac f{1-f}},\quad
C_j/C_{j-1}=f^2\frac{2j}{2j+3}.
$$

Indeed substitution and integration by parts give

$$
\int_0^\infty\frac{s^n\,ds}{(r^2+cA^2+s^2)^{n+1}}
=\frac{(j!)^2}{2(2j+1)!(r^2+cA^2)^{j+1}}.
$$

For $j=0$ retain $w$ and substitute $z=s^2/A^2$. The improved multiplier
of $C_0$ is the supremum over $y=1/x^2$ of

$$
\frac{B_1(x)y}{w(y)}\int_0^\infty\frac{w(z)\,dz}{(y+c+z)^2}.
$$

At $A=0$ use the limiting row at infinity with constant weight multiplier.

## 4. Exact bounds in `verify_certificate.py`

Set $M=\max(m,1/m)$. On each of the 13 closed bands covering $1\le M\le51/5$
use both $f=M/(1+M)$ (`heavy`) and $f=1/(1+M)$ (`light`). If `low` and
`high` bracket $f$, use $c=2\,\mathrm{low}(1+\mathrm{low})$ in the
upper bounds. This replacement is made **before** normalizing the radial
density, since the unnormalized integrand decreases with $c$. Bound the
constant coefficient of $E^2$ at `low` and the quadratic coefficient at
`high`. All replacements therefore hold simultaneously across the band.

**First order.** $W$ as a function of $d_x$ is positive, decreasing and
convex: $F$ itself has these properties by differentiation, and so does
$1/d_x$. Thus $W$ is convex in $t$ and its even part increases in $|t|$.
The axial eigenvalue dominates both transverse ones since the weighted
average of $t^2$ is at least $1/3$ by monotone covariance. Hence
$B_1=3\int_{-1}^1 t^2 W\,dt/2$. For $0\le x\le1$ substitute
$d_x=1+x(2z-1)$ to obtain

$$
B_1=J(E,x):=3\int_0^1 [2z-1-2xz(1-z)]^2 F(E,1+x(2z-1))\,dz.
$$

At $x=0$ use continuity. For $x\ge1$ homogeneity gives
$B_1=J(E/x,1/x)/x$. In either formula take the maximum energy on the
bin since $F$ increases in energy. At fixed energy the integral increases
with the parameter in $[0,1]$: pair $2z-1=\pm h$, $h\ge0$. With
$b'=2xz(1-z)$ the pair is $(h^2+b'^2)(F_-+F_+)+2hb'(F_--F_+)$,
where $F_\pm=F(E,1\pm xh)$. The sum increases by convexity and the
nonnegative difference increases by monotonicity. Use the right endpoint.

**Angular interpolation.** `angular` bounds the convex factor
$F(E,1+x(2z-1))$ by its chords on 48 equal subintervals of $[0,1]$.
For each linear nodal hat, `hats` integrates the coefficients of $1,x,x^2$
in $3[2z-1-2xz(1-z)]^2$ against that hat. Each coefficient is rounded up
at scale $10^9$, including negative coefficients, which is valid since
$x\ge0$. The integrated polynomial is nonnegative. For squared energy $v$,
`root_upper` uses $(1+\lfloor\sqrt{\lfloor 10^{18}v\rfloor}\rfloor)/10^9$.
Thus the nodal values are rational: after clearing denominators the ratio
in $F$ is $(2500E+950d)/(950E+4639d)$. Each product is rounded upward.

**Radial rows.** `bounds` uses 600 equal bins in $1/x$ followed by 600
equal bins in $x$ in reverse order, so $y$ runs from zero to infinity.
For bin endpoints $l,r$ in the gridded variable and the corresponding
upper energy $E_*$ (for $E/x$ or $E$), the upper $y$-edge and the bound
for $B_1 y/(y+c)$ are respectively

$$
\begin{array}{c|c|c}
\text{variable} & y_{\rm end} & \text{row factor} \\ \hline
1/x & r^2 & J(E_*,r)\,r^3/(r^2+c) \\
x & 1/l^2 & J(E_*,r)/(1+cl^2).
\end{array}
$$

Here $1/0^2$ means the infinite edge. In each row `angular` supplies the
upper bound for $J$. The integer values in [witnesses.json](witnesses.json)
define a positive nondecreasing step function $w$ in this order. Under the
probability density $(y+c)/(y+c+z)^2$ its expectation is

$$
w_1+\sum_s\Delta w(s)\frac{y+c}{y+c+s},
$$

where $s$ ranges over the finite jumps. This follows by integrating the
density from $s$ to infinity. Every jump is nonnegative, so `schur` uses
the upper $y$-edge and rounds each jump contribution upward to an integer.
For the unbounded bin the limiting expectation is the last weight. The
row factor times this upper expectation divided by the actual bin weight
bounds the expression in §3. Either adjacent convention at a bin boundary
gives the same integral and is covered by the corresponding row bound.

**Higher odd orders.** For light, trace gives $B_n\le(n+2)/a$ since
$F\le1/a$ and the angular average of $1/d_x$ is $1/\max(1,x)$.
For heavy, $c\ge3/2$. On $x\le4/5$ replace $W$ by its even part in the
tensor integral. Its maximum is at the poles and bounded by
$[F(E,1-x)/(1-x)+F(E,1+x)/(1+x)]/2$. This increases in $x$ at fixed
energy by convexity. Use upper bin endpoints in this bound, lower in
$(1+cx^2)^2$, and use the unweighted norm from §3.
For $x\ge4/5$, $B_1\le7/(5a)$: in the first-order formula replace $F$ by
$1/a$ and integrate to get $(1+2x^2/5)/a$ for $x\le1$, or the reciprocal
version. The unnormalized Gram norm cannot increase when adding two tensor
indices: slice a unit tensor in those indices, apply Cauchy–Schwarz against
the unit vector $\omega\otimes\omega$, and sum the squared slice norms.
Thus $B_3\le7/(3a)$ and subsequent factors are at most $7/5<1+16c/25$.
This explains the single uniform `higher` multiplier for all heavy $j\ge1$.

**Summation.** The verifier checks $\pi>3.14159$ using the alternating
series in Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$: six
terms give a lower bound for the first arctangent and three an upper bound
for the second. It rounds the square root in $C_0$ up and uses `high` for
the ratios. Write $q_*=\mathrm{high}^2$. In the heavy series the multiplier
is constant for $j\ge1$; in the light series the trace factor changes the
successive ratio to $q_*\,2j/(2j+1)$. Hence the terms after $j=120$ cost
at most the last term times $q_* /(1-q_*)$ in either series.

The [exact replay](proof_verification_output.txt) gives the largest sum
on $[101/10,51/5]$. With $S$ denoting the sum of the two bounds on any band,

$$
S\le\frac{996042405325051}{10^{15}}<\frac{997}{1000}<1.
$$

Thus $T_p+T_k\ge-SI$. Combining this with §1 and using species interchange
for the reciprocal interval proves

$$
\mathcal Q=\mathcal D-U+T_p+T_k\ge(1-S)I\ge\frac{3}{1000}I.
$$
