# Why the power sums detect a regular polygon

For $n \geq 3$, represent each point by $z_j=x_j+i y_j$. Subtract the
centroid to remove translation, then take powers and sum over all points.

$$
w_j=z_j-\frac{1}{n}\sum_{\ell=1}^{n}z_\ell,
\qquad p_k=\sum_{j=1}^{n} w_j^k.
$$

**Exact criterion.** If the points are not all identical, they form the
vertices of a regular $n$-gon exactly when $p_2=\cdots=p_{n-1}=0$.
Centering already gives $p_1=0$.

## Why both directions hold

For a regular polygon, the centered vertices are $a\omega^j$ for
$j=0,\ldots,n-1$, where $a\ne 0$ and $\omega=e^{2\pi i/n}$.
For $1\leq k<n$, the ratio $\omega^k$ differs from one, so

$$
p_k=a^k\frac{1-\omega^{kn}}{1-\omega^k}=0.
$$

Conversely, let $e_k$ be the elementary symmetric polynomials in the
centered vertices, with $e_0=1$. Newton's identities give

$$
k e_k=\sum_{r=1}^k(-1)^{r-1}e_{k-r}p_r.
$$

If $p_1,\ldots,p_{n-1}$ vanish, so do $e_1,\ldots,e_{n-1}$. Hence

$$
\prod_{j=1}^n(t-w_j)=t^n+(-1)^n e_n=t^n-c.
$$

If $c=0$, all the points coincide. Otherwise choose $a$ with $a^n=c$.
The roots are exactly the $n$ distinct points $a\omega^j$, equally spaced
on a circle. This also explains why we stop before $p_n=na^n$.

## What stays invariant

Permuting the points leaves each sum unchanged. A transformation
$z_j\mapsto b+\lambda z_j$ sends $p_k$ to $\lambda^k p_k$.
Thus any nonzero common scale preserves the zero test, including the
normalization in our preprocessing. A rotation through $\theta$ multiplies
$p_k$ by $e^{ik\theta}$, so $|p_k|^2$ is a rotation-invariant polynomial in
the real coordinates. This squared magnitude uses complex conjugation
and lies outside the ring of polynomials in the $z_j$ alone.

## Which equations vanish?

Any polynomial in the $z_j$ invariant under translations and permutations
can be evaluated on the centered coordinates and is symmetric in them.
By the fundamental theorem of symmetric polynomials and Newton's identities,
it belongs to $A=\mathbb{C}[p_2,\ldots,p_n]$. Conversely, each generator
has both invariances.

In $A$, the ideal of polynomials vanishing on every regular polygon is
$I=(p_2,\ldots,p_{n-1})$. Indeed, modulo $I$ only a polynomial in $p_n$
remains. On regular polygons $p_n=na^n$ takes every nonzero complex value,
so this remaining polynomial vanishes identically if it vanishes on all
regular polygons. Thus $A/I$ is a polynomial ring in one variable.

## Why check more than the second power?

For example, the vertices of an equilateral triangle on the unit circle
at $1,\omega,\omega^2$ with $\omega=e^{2\pi i/3}$, plus its center,
give $p_2=0$ but $p_3=3$. The second power alone would miss this case.
For measured points, a nonzero sum can also come from measurement error.
The exact criterion alone cannot tell these cases apart.
