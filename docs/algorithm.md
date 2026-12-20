# Which vertex orders are possible?

Number the vertices of a regular polygon counterclockwise, starting at
zero. The input may list them in any order. Once we recover the boundary,
a starting vertex and a step describe any regular traversal.

## Traversals and symmetries

The symmetric group $S_n$ acts on tuples by permuting positions. For
distinct vertices the stabilizer of a tuple is trivial. The stabilizer
of its undirected cycle is the dihedral group $D_n$. Choose a starting
vertex and one of its two neighbors. This fixes the rest of the walk.
Thus each cycle has $2n$ descriptions and the $n!$ tuples represent
$(n-1)!/2$ distinct cycles.

A regular traversal advances by a constant step $1\le s<n$ modulo $n$. Equal
chords allow steps $s$ and $-s$, but changing direction would immediately
revisit a vertex. Starting at $a$, the walk visits $a+js \pmod n$.

| Step | Traversal | Field in the geometric result |
|---|---|---|
| $s=1$ or $n-1$ | Convex boundary | `convex_steps` |
| Other $s$ with $\gcd(s,n)=1$ | A single regular star | `star_steps` |
| $\gcd(s,n)=d>1$ | $d$ components of $n/d$ vertices each | `degenerate_component_counts` |

The first two rows give the affine permutations $j\mapsto a+sj$ with
$s$ a unit modulo $n$. They form a subgroup of $S_n$. Its orbits define
equivalence under changes of start and coprime step. Restricting the
step to $\pm1$ gives the finer equivalence of tracing the same cycle.
There are $n$ starting vertices and $\varphi(n)$ coprime steps. This
gives $n\varphi(n)$ regular orderings and $\varphi(n)/2$ undirected
regular cycles. Exactly $2n$ orderings trace the convex boundary.

For an octagon, steps 3 and 5 trace one star in opposite directions.
Step 2 visits only four vertices before returning to the start.
`step_components(order, 2)` returns both squares, where `order` is
the list of input indices in boundary order.

## When sorting by angle works

Let $w_j$ be the measurements after subtracting their centroid and
$m=\min_j |w_j|$. If a regular polygon fits, let $e_j$ be its measurement
errors and $\mu$ their mean. Centering changes each error to

$$
e_j-\mu = \frac{n-1}{n}e_j-\frac1n\sum_{k\ne j}e_k,
\qquad |e_j-\mu| < b = \frac{2(n-1)}n\varepsilon.
$$

If $b<m\sin(\pi/n)$, each centered measurement differs in angle from
its true centered vertex by at most $\arcsin(b/m)<\pi/n$. The true
vertices are $2\pi/n$ apart in angle, so these sectors cannot overlap.
Sorting by angle takes $O(n\log n)$ time and determines the boundary up
to a cyclic shift for every possible fit.

The geometric test divides the centered coordinates and $\varepsilon$
by the larger of the maximum centered radius and $\varepsilon$. It
requires both $m\sin(\pi/n)-b$ in these units and the smallest angular
gap in radians to exceed $10^{-8}$. Otherwise it returns `inconclusive`.
This includes repeated measurements. Two identical measurements can still
admit a fit if their common error disk contains two distinct vertices.

## How the solver decides

For a fixed order, write the proposed vertices as $c+au_j$, where
$u_j=e^{2\pi i j/n}$. The center is $c$, and the complex number $a$
sets the radius and orientation. For the residuals $r_j=w_j-c-au_j$ we need
$\max_j |r_j|<\varepsilon$. A linear program minimizes the largest
projection of the residuals onto 8 equally spaced directions. If the
result leaves the decision open, the solver retries with 16, 32 and 64.

* The largest Euclidean residual of the proposed fit gives an upper
  bound. A value below the limit confirms a fit.
* The solver projects the dual weights off the constant and root vectors
  and scales the resulting vector $v$ so $\sum_j|v_j|\le1$. For every fit
  in this order, $\operatorname{Re}\langle v,w\rangle=\operatorname{Re}\langle v,r\rangle$
  is at most $\max_j|r_j|$. A lower bound above the limit rules out the order.

The solver allows for rounding in both comparisons. If neither bound
decides the case, `conditional_cyclic_order` records the order a fit
would have to follow.

The combined method also checks the [invariant bounds](error-bounds.md)
and tries a [least-squares fit](reconstruction.md). A failed bound can
rule out every order. A fit confirms compatibility only if each point
lies within the limit. When the angle test cannot establish an order,
the solver can retry the linear program in the reconstructed order.
Failure there leaves other orders open. Conflicting evidence or an
unresolved case gives `inconclusive`.
