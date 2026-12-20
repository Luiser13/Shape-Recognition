# Regular polygons and centered power sums

For $n\geq 3$ points $z_j=x_j+i y_j$, define the centered coordinates
$w_j$ and their power sums $p_k$ by

$$
w_j=z_j-\frac{1}{n}\sum_{\ell=1}^{n}z_\ell,
\qquad p_k=\sum_{j=1}^{n} w_j^k.
$$

Assume at least two points differ. The points form a regular $n$-gon
if and only if $p_2=\cdots=p_{n-1}=0$. Centering gives $p_1=0$ for any input.

Consider an equilateral triangle with vertices $1,\zeta,\zeta^2$,
where $\zeta=e^{2\pi i/3}$. Add its center $0$ as a fourth point.
These four points give $p_2=0$ and $p_3=1+1+1+0=3$.
For a square, both sums vanish.

The criterion assumes exact arithmetic. Measurement error and rounding
can both produce nonzero sums for a regular polygon. The
[measurement error bounds](error-bounds.md) quantify the first effect.

## Proof

The centered vertices of a regular $n$-gon are $a\omega^j$ for
$j=0,\ldots,n-1$, where $a\ne0$ and $\omega=e^{2\pi i/n}$.
For $1\leq k<n$, the geometric series has ratio $\omega^k\ne1$, so

$$
p_k=a^k\frac{1-\omega^{kn}}{1-\omega^k}=0.
$$

At degree $n$, every term equals $a^n$, so $p_n=na^n\ne0$.

Conversely, suppose $p_1=\cdots=p_{n-1}=0$. Let $e_0=1$ and let
$e_k$ denote the elementary symmetric polynomial of degree $k$ in the
$w_j$. Newton's identities give

$$
k e_k=\sum_{r=1}^k(-1)^{r-1}e_{k-r}p_r.
$$

For $1\leq k<n$, every term on the right vanishes, so $e_k=0$.
Expanding the polynomial with roots $w_j$ gives

$$
\prod_{j=1}^n(t-w_j)=t^n+(-1)^n e_n=t^n-c.
$$

If $c=0$, all points coincide. Otherwise choose $a$ with $a^n=c$.
The roots $a\omega^j$ are distinct and equally spaced on a circle.

## Symmetries

Reordering the points leaves each sum unchanged. Centering cancels
translations. Rescaling by $\lambda\ne0$ multiplies $p_k$ by $\lambda^k$
and preserves which sums vanish.

A rotation through $\theta$ multiplies $p_k$ by $e^{ik\theta}$ and
preserves $|p_k|^2$. For $2\leq k\leq n$, this squared magnitude is a
polynomial in the real coordinates $x_j,y_j$. It depends on complex
conjugates, so it lies outside $\mathbb{C}[z_1,\ldots,z_n]$.

## The vanishing ideal

The ring of polynomials in the $z_j$ invariant under translations and
permutations is $A=\mathbb{C}[p_2,\ldots,p_n]$. Each generator has both
symmetries. Conversely, any such polynomial $f$ satisfies $f(z)=f(w)$.
The fundamental theorem of symmetric polynomials expresses $f(w)$ in
terms of the $e_k$. Newton's identities and $p_1=0$ then give $f\in A$.

Every polynomial in $I=(p_2,\ldots,p_{n-1})$ vanishes on regular $n$-gons.
If $f\in A$ vanishes on all regular $n$-gons, reduce $f$ modulo $I$ to
obtain $g(p_n)$. Since $p_n=na^n$ takes every nonzero complex value,
$g$ has infinitely many roots. Thus $g=0$ and $f\in I$. The vanishing
ideal in $A$ is therefore $I$, with $A/I\cong\mathbb{C}[p_n]$.
