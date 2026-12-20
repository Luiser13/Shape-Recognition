# How much noise can the methods handle?

We [compared the three methods](results.md) on 528 synthetic inputs.
The geometric test confirmed 192 of 384 regular polygons. The combined
method confirmed 377 and left seven unresolved. Neither method rejected
a regular polygon.

In the first 256 trials, we drew errors uniformly in a disk. At error
limits of 1% and 10% of the radius, the geometric test confirmed all 128
polygons. At 25% it confirmed the squares and pentagons but left the
octagons and dodecagons unresolved. At 50% it confirmed none. The
[angular bound](algorithm.md#when-sorting-by-angle-works) tightens as the
number of vertices grows. The combined method confirmed all 256.

Both methods rejected all 144 negative controls. The invariant test
rejected 96 and returned `candidate` for the other 48, including every
rectangle. Treating a candidate as a confirmed fit would give 48 false
positives. The 16 rectangle trials are transformed copies of one rectangle.

Since the combined method decided all 400 initial cases, we added 128
trials with every error at 99% of its limit. It confirmed 121. All seven
`inconclusive` results occurred among the 16 dodecagons with an error
limit of half the radius.

## Reproduce the comparison

Run these commands in the repository root. Only the last command needs
Matplotlib.

```sh
python -m pip install -r requirements-plot.txt
python experiments.py --seed 2026 --repeats 16
python plot_results.py
```

`experiments.py` calls `recognize_combined` once per input. The
[CSV](results.csv) lists decision counts for the geometric, invariant
and combined methods in that order. `plot_results.py` reads these counts
and replaces the table and figure. We used Python 3.12.6, NumPy 2.4.2,
SciPy 1.16.2 and Matplotlib 3.10.6.

## How we know the labels

The generator follows the family order below. Within each family it
visits sizes in ascending order, then error ratios in ascending order
for each size. Each combination has 16 trials. The `noise` column records
the allowed error $\varepsilon$ divided by the reference radius $R$.

| Family | Sizes | $\varepsilon/R$ | Inputs |
|---|---|---|---:|
| `regular` | 4, 5, 8, 12 | 0.01, 0.10, 0.25, 0.50 | 256 |
| `close_pair` | 4, 5, 8, 12 | 0.01, 0.10 | 128 |
| `rectangle` | 4 | $0.68/\sqrt{5}$ | 16 |
| `boundary` | 4, 5, 8, 12 | 0.25, 0.50 | 128 |

For each input we shuffle the points, choose a uniform rotation and
draw $\log_{10} R$ uniformly on $[-1,1]$. Each center coordinate is
uniform on $[-4R,4R]$. The `regular` cases have independent errors
uniform in the open disk of radius $\varepsilon$. The `boundary` cases
have independent uniform error directions and fixed length
$0.99\varepsilon$. In both families the original vertices give a fit.
We add no noise to the negative controls.

### A close pair on a circle

For a regular $n$-gon the shortest chord is at least $\sin(\pi/n)$ times
the longest. Each measured distance differs from its true value by less
than $2\varepsilon$. So the smallest and largest measured distances
$d$ and $D$ must satisfy

$$
d+2\varepsilon > \sin(\pi/n)(D-2\varepsilon).
$$

On the unit circle we move vertex 1 to a uniform angle between 0.02 and
0.15 radians from vertex 0. The left side is at most 0.35. Vertices 0
and $\lfloor n/2\rfloor$ still give $D\ge2\cos(\pi/10)$, including for
the pentagon. The right side is at least
$\sin(\pi/12)(2\cos(\pi/10)-0.2)>0.44$. No regular polygon fits.

### A rectangle near the limit

The corners $(\pm a,\pm b)$ have coordinate standard deviations $a,b$.
A quarter turn preserves a centered square and swaps the axes up to sign.
Its coordinate standard deviations therefore have the same value $s$
in any orientation. Centering cannot increase the error norm. Applying
the reverse triangle inequality to each centered coordinate bounds
the mean squared distance for any pairing of corners with vertices.

$$
\frac14\sum_{j=1}^4 |e_j|^2\ge(a-s)^2+(b-s)^2\ge (a-b)^2/2.
$$

For $a=2,b=1$ the root mean squared distance is at least
$1/\sqrt{2}>0.68$. Even the square with corners $(\pm1.5,\pm1.5)$,
which attains this bound at every corner, misses the limit. Dividing
the coordinates and limit by $\sqrt{5}$ gives the unit radius case.

The same argument exposes a limit of the combined method outside the
sample. The rectangle $(\pm4,\pm1)$ cannot fit a square at
$\varepsilon=2.1$ because $3/\sqrt{2}>2.1$. The invariants admit a
candidate and the angle test cannot establish the order, so the combined
method returns `inconclusive`.
