# How far can a power sum move?

Suppose each measured point lies within distance $\varepsilon$ of a
different vertex of a regular $n$-gon. Let $w_j$ be the centered
measurements. Use the same unit of length for $w_j$ and $\varepsilon$.

Measurement errors can shift the centroid. Move one vertex of a
square right by $d$ and the other three left by $d$. The centroid moves
left by $d/2$, so the first centered vertex moves by $3d/2$. We can
bound the total squared error even when one centered error exceeds
$\varepsilon$.

## A bound that needs no vertex order

Write the measured radii as $r_j=|w_j|$ and their mean as $m$.
For each degree $2\le k<n$, define

$$
S_{k,j}=\sum_{\ell=0}^{k-1}r_j^{k-1-\ell}m^\ell,
\qquad
B_k=\sqrt{n}\,\varepsilon\sqrt{\sum_{j=1}^n S_{k,j}^2}.
$$

Then $|p_k|=|\sum_j w_j^k|\le B_k$. In exact arithmetic, a single
violation rules out a regular polygon within the error bound. Passing
all the inequalities does not prove that a polygon fits. The bounds
cover measurement error only. Floating-point comparisons also need
to account for rounding.

## Proof

Let $u_j$ be the $n$th roots of unity in the unknown order that matches
the measurements. For some complex center $c$, multiplier $b\ne0$ and
errors $|e_j|<\varepsilon$, the measurements equal $c+bu_j+e_j$.
Since $\sum_j u_j=0$, centering gives $w_j=bu_j+e_j-\mu$, where
$\mu$ is the mean error. Thus

$$
\sum_j |w_j-bu_j|^2
=\sum_j |e_j|^2-n|\mu|^2 \le n\varepsilon^2.
$$

The true radius $|b|$ is unknown. We can bound the radius of a
least-squares fit instead. Project $w$ onto the complex line spanned by
$u$. The projection $au$ has coefficient

$$
a=\frac{1}{n}\sum_j w_j\overline{u_j},
\qquad |a|\le \frac{1}{n}\sum_j r_j=m.
$$

The projection minimizes the sum of squared residuals, so
$\|w-au\|_2\le \|w-bu\|_2\le\sqrt n\,\varepsilon$.
We only use this projection in the proof.

The [exact power sums](invariants.md) of $au$ vanish for $2\le k<n$,
even if $a=0$. After factoring out $w_j-au_j$ from each difference of
powers, the remaining factor has magnitude at most $S_{k,j}$ because
$|au_j|\le m$. The triangle inequality and Cauchy-Schwarz give

$$
\begin{aligned}
|p_k|
&=\left|\sum_j\bigl(w_j^k-(au_j)^k\bigr)\right|\\
&\le \sum_j |w_j-au_j|\, S_{k,j}\\
&\le \|w-au\|_2\,\|S_k\|_2 \le B_k.
\end{aligned}
$$

## Degree and numerical stability

The implementation starts at $S_{1,j}=1$ and uses
$S_{k,j}=r_j S_{k-1,j}+m^{k-1}$. This works even when $r_j=m$.
After normalization, $r_j,m\le1$, so $S_{k,j}\le k$ and
$B_k\le nk\varepsilon$. On the unit circle this last bound is an equality.
Higher degrees then allow larger deviations, although they can still
detect irregularities that lower degrees miss.

The factor $nk$ is sharp to first order. On a unit polygon choose
$e_j=d\,\overline{u_j}^{\,k-1}$ with $0<d<\varepsilon$. These errors
have mean zero. Each linear term $ku_j^{k-1}e_j$ equals $kd$, so
$p_k=nkd+O(d^2)$. As $\varepsilon$ tends to zero with
$d/\varepsilon$ tending to one, $|p_k|/B_k$ tends to one.

## Recognition with measured points

The recognizer centers the points and divides both the coordinates and
$\varepsilon$ by the larger of the maximum centered radius and the error
bound. If the scaled $\varepsilon$ equals one, the measurement error
covers the entire radius. The result is `inconclusive`, even when all
points coincide and every sum vanishes.

### A first check on the radii

The standard deviation of the measured radii cannot exceed $\varepsilon$.
The mean $m$ minimizes the sum of squared deviations. Taking the true
radius $|b|$ as another possible value and applying the reverse triangle
inequality gives

$$
\frac{1}{n}\sum_j(r_j-m)^2
\le \frac{1}{n}\sum_j(r_j-|b|)^2
\le \frac{1}{n}\sum_j|w_j-bu_j|^2
\le \varepsilon^2.
$$

This check can rule out points that pass every power sum bound. For
example, the four points $\pm(1+d),\ \pm i(1-d)$ with $0<d<1$ have
radii of standard deviation $d$. Here $p_3=0$, $p_2=8d$, and
$B_2=8\varepsilon\sqrt{1+d^2/4}$. Both sums pass whenever
$\varepsilon\ge d/\sqrt{1+d^2/4}$, even if $\varepsilon<d$.

### Rounding and decisions

The code compares each measured quantity with its bound after scaling.
Write $u$ for the gap between one and the next larger double. The
comparison margin is $64nu$ for the standard deviation and
$64nu\,k\max(n,B_k)$ for a power sum. Centering and summation involve
$n$ terms. Raising a point to the $k$th power can amplify small errors
by a factor of $k$ on the unit disk. The scale $n$ allows for cancellation
even when the sum is close to zero. The factor 64 is a safety margin.
The proof above covers measurement error in exact arithmetic and does
not certify floating-point rounding.

A violation larger than the margin gives `incompatible`. A comparison
within the margin gives `inconclusive` unless a later check rules out a
fit. Otherwise the result is `candidate`. Only `incompatible` rejects the
input. The other two outcomes leave the possibility of a fit open.
