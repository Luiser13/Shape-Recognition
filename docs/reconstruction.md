# Least-squares reconstruction

Given measured points $z_0,\ldots,z_{n-1}$, we choose a regular polygon
and match each point to a different vertex. We minimize the sum of
squared distances over the center $c$, a complex multiplier $a$ and a
permutation $\sigma$. With $\omega=e^{2\pi i/n}$ and $u_j=\omega^j$,
the objective is

$$
E^2=\sum_{j=0}^{n-1}|z_{\sigma(j)}-c-au_j|^2.
$$

The radius is $|a|$ and the argument of $a$ sets the orientation.
If all measurements coincide, shrinking the radius towards zero makes
the error arbitrarily small. No polygon of positive radius attains the
minimum, so the function raises a `ValueError`.

## Fit a given order

The vectors of ones and roots are orthogonal because $\sum_j u_j=0$.
Both have squared norm $n$. Projecting onto them gives

$$
c=\frac1n\sum_j z_j,\qquad
w_j=z_j-c,\qquad
a_\sigma=\frac1n\sum_j w_{\sigma(j)}\overline{u_j}.
$$

By Pythagoras, $E_\sigma^2=\sum_j|w_j|^2-n|a_\sigma|^2$.
The best order therefore maximizes $|a_\sigma|$. The code measures
distances directly to avoid subtracting nearly equal squared norms.

## When sorting by angle suffices

First sort the measurements by angle around $c$. Let $E$ be the resulting
error norm and $m=\min_j|w_j|$. If $E<m\sin(\pi/n)$, this order is optimal.

Any better fit would have the same centroid and each vertex error would
be at most $E$. The disk of radius $E$ around each $w_j$ subtends a
half-angle of at most $\arcsin(E/m)<\pi/n$ at the origin. Thus each
measurement lies in the angular sector of its assigned vertex. These
sectors have disjoint interiors, so the order can only change by a cyclic
shift. Such a shift leaves the fitted polygon unchanged.

## Searching the remaining cases

For $(10,0),(2,1),(-2,1),(-10,-2)$, angular order gives $E^2=115.5$.
The order $0,2,3,1$ gives $E^2=105$. To find the best order without
listing all permutations, consider the convex hull of the coefficients
$a_\sigma$ in the complex plane.

The largest magnitude occurs at a hull vertex, since the magnitude of
a convex combination cannot exceed the largest magnitude of its terms.
To find a point farthest in a unit direction $d$, maximize
$\operatorname{Re}(\overline d\,a_\sigma)$. This is a linear assignment
problem with row $j$ for a root, column $i$ for a measurement and weight

$$
W_{ji}=\operatorname{Re}(\overline d\,\overline{u_j}\,w_i).
$$

A cyclic shift multiplies a coefficient by $\omega$. The hull therefore
repeats after a rotation of $2\pi/n$. Start at a point $x$ farthest to
the right and trace only the counterclockwise boundary up to $\omega x$.

For each chord from $x$ to $y$, query the outward normal
$d=-i(y-x)/|y-x|$. If no point projects beyond the chord, the chord
lies on a supporting line. Its endpoints suffice. Otherwise the new
point lies on the intervening boundary arc. Split the chord there and
repeat on both parts. Each split adds a distinct coefficient on that
arc, so in exact arithmetic this finite search finds a global optimum.

The angle check takes $O(n\log n)$ time. The fallback stores an
$n\times n$ matrix and solves an assignment problem for each chord.
Its cost depends on the number of hull vertices. In scaled coordinates
the code allows a margin of $64n$ times machine epsilon in the angle
check and the chord comparison. Floating-point ties can change which
order the solver returns.

## The largest individual error

For $1.1,i,-1,-i$, least squares gives $c=0.025$ and $a=1.025$.
Its largest error is $0.05$. The square with $c=0.03$ and $a=1.03$
has a larger sum of squared errors but a smaller maximum error of
$0.03\sqrt{2}$. With a per-point limit of $0.045$, this second square
fits. A least-squares fit that exceeds the limit cannot rule out every
regular polygon.
