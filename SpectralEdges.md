# Sharp exchange edges relative to the diagonal

Use the notation of [Proof.md, §§1–2](Proof.md). For a nonzero charge $Y$,
the relative quotient of a form $T$ is $T[Y]/\mathcal D[Y]$, where
$\mathcal D$ is `diagonalTerm`. All statements below hold for fixed $\mu>0$.

**Double exchange.** For every $m>0$ the lower and upper spectral edges
of $U$ relative to $\mathcal D$ are $-1$ and $+1$. The signed double
exchange $-U$ has the same two edges.

**Combined exchange.** For $5/51\le m\le51/5$,

$$
\inf_{Y\ne0}\frac{\mathcal E[Y]}{\mathcal D[Y]}=-1,
\qquad \mathcal E=T_p+T_k-U.
$$

The sequence giving the upper bound on this infimum works at every mass.
The matching lower bound here uses unrestricted positivity only on the
stated interval.

## The relative operators

The squared norm $\mathcal D[Y]=2\pi^2\eta\int D|Y|^2$ makes the charge
domain a Hilbert space. Indeed $D^2=q^2+g^2(P_1^2+P_2^2)+\eta\mu$ is
comparable to $1+q^2+P_1^2+P_2^2$ for fixed $m,\mu>0$, and the change
from charge coordinates is invertible and linear. The bounds in §§1–2 give

$$
|U|\le\mathcal D-I,\qquad
|T_p|+|T_k|\le\frac{1}{ag}\left(\frac{1}{1-f}+\frac{1}{f}\right)I,
\qquad 0\le I\le\mathcal D.
$$

Thus the polarized forms define bounded self-adjoint operators in this
space. The infimum and supremum of each relative quotient are its spectral
edges. In particular the spectrum of the double exchange lies in $[-1,1]$.

## A logarithmic cutoff

Fix $\epsilon\in\{-1,1\}$. Choose a bounded, compactly supported $G$ with
$\|G\|_2>0$ and $G(P_2,P_1)=\epsilon G(P_1,P_2)$. For instance, take the
indicator of a product of two disjoint balls plus $\epsilon$ times the
indicator of the swapped product. For $R>1$ set

$$
Y_R(P_1,P_2,q)=G(P_1,P_2)\,|q|^{-2}\mathbf 1_{\{1<|q|<R\}}.
$$

These charges are bounded and compactly supported for each finite $R$.
Write $dP=dP_1\,dP_2$. Since $L$ is bounded on the support of $G$,
$\sqrt{r^2+2L^2}-r\le L^2/r$ uniformly there. Polar integration gives

$$
\begin{aligned}
\mathcal D[Y_R]
&=8\pi^3\eta\int |G|^2\int_1^R\frac{\sqrt{r^2+2L^2}}{r^2}\,dr\,dP\\
&=8\pi^3\eta\|G\|_2^2\log R+O(1).
\end{aligned}
$$

In $U$, the two radial volume factors cancel the two inverse squares,
and the swap gives the sign $\epsilon$. Thus

$$
U[Y_R]=16\pi^2\eta\epsilon\int |G|^2
\int_1^R\int_1^R\frac{dr\,ds}{r^2+s^2+2L^2}\,dP.
$$

Deleting $2L^2$ changes the inner integral by at most
$2L^2\int_1^\infty\int_1^\infty(r^2+s^2)^{-2}\,dr\,ds$, uniformly bounded
on this support. The remaining integral is

$$
\int_1^R\left[\arctan(R/r)-\arctan(1/r)\right]\frac{dr}{r}
=\frac{\pi}{2}\log R+O(1),
$$

because the difference between $\pi/2$ and the bracket is nonnegative
and at most $r/R+1/r$. The leading coefficient in $U[Y_R]$ is therefore
$\epsilon$ times that in $\mathcal D[Y_R]$. Both signs occur, proving
sharpness of the two edges. This argument concerns extrema, not the
presence or absence of gaps between them.

## The singles and the combined infimum

By §1 and $D\ge\sqrt{2}L$,

$$
H\le C_a L,\qquad C_a=a+\frac{2(1-a^2)}{\sqrt{2}+a}.
$$

Consequently $I[Y_R]\le 8\pi^3\eta C_a\int L|G|^2\,dP\int_1^R r^{-2}\,dr$
is bounded independently of $R$. The absolute estimates for the singles
give $T_p[Y_R],T_k[Y_R]=O(1)$. Taking $\epsilon=1$ now yields

$$
\frac{\mathcal E[Y_R]}{\mathcal D[Y_R]}\longrightarrow-1,
\qquad \frac{\mathcal Q[Y_R]}{\mathcal D[Y_R]}\longrightarrow0.
$$

For $5/51\le m\le51/5$, §4 gives $\mathcal D+\mathcal E\ge(3/1000)I\ge0$,
so every relative exchange quotient is at least $-1$. This proves equality
of the infimum there. Since $I[Y]>0$ for nonzero $Y$, the infimum is not
attained there. In particular no estimate $\mathcal Q\ge c\mathcal D$ with
$c>0$ can hold, even at a single fixed mass in that interval.
