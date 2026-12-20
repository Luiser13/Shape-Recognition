# Shape recognition

Could $n$ points in any order come from a regular $n$-gon?
Supply at least three finite coordinate pairs and a finite error limit
$\varepsilon>0$. A polygon fits if it has positive radius and each point
matches a different vertex at a Euclidean distance less than $\varepsilon$.

The [geometric method](docs/algorithm.md) recovers the boundary order
when the error is small enough. It describes the convex boundary, regular
stars and disconnected traversals. The invariant test checks the radii and
[centered power sums](docs/invariants.md) without sorting the points.
The combined method runs both tests and tries to reconstruct a polygon.

## Install and test

Run these commands in the repository root with Python 3.12.

```sh
python -m pip install -r requirements.txt
python -m unittest
```

The [experiment guide](docs/experiments.md) explains how to reproduce
the [comparison of the three methods](docs/results.md).

## Run both checks and reconstruct the polygon

The command reads a JSON array of points from standard input. For example,
run this in PowerShell with a per-vertex error limit of 0.045.

```powershell
'[[1.1,0],[0,1],[-1,0],[0,-1]]' | python recognize_shapes.py 0.045 --method combined
```

In Python, call `recognize_combined(points, epsilon)` from `recognize_shapes`.
The result includes the overall `status` and `reason`, both individual
checks and the least-squares reconstruction. In this example the geometric
solver finds a square within the limit. The least-squares square has a
maximum error of 0.05. It minimizes the total squared error, so another
square can have a smaller maximum error.

| Combined status | What it means |
|---|---|
| `compatible` | At least one regular polygon fits the measurements. |
| `incompatible` | A necessary condition fails or the geometric solver rules out a fit. |
| `inconclusive` | Neither conclusion is justified, or the checks conflict. |

When geometry cannot establish the vertex order, the solver can try the
order from `reconstruction`. A successful refit gives the reason
`reconstructed_order`. Failure for that order leaves other orders open.
If all points coincide or the fit exceeds numerical range, the result
includes `reconstruction_error` and sets `reconstruction` to `null`.

Omit `--method` for the geometric test, or use `--method invariants`
to check only the radii and power sums. All indices start at zero and
refer to the original input.

## Check the invariants

```python
from invariants import recognize_invariants

points = [[1.005, 0], [-1, 0], [0, 1], [0, -1]]
print(recognize_invariants(points, epsilon=0.01))
```

This example returns `{"status": "candidate"}`. The points pass all
[error bounds](docs/error-bounds.md#recognition-with-measured-points).
A geometric fit can confirm whether a regular polygon exists.
`incompatible` means a bound failed. `inconclusive` means the error
covers the radius or a comparison was too close to call.

## Reconstruct the polygon

```python
from geometry import reconstruct

fit = reconstruct([[1.1, 0], [0, 1], [-1, 0], [0, -1]])
print(fit["center"], fit["radius"])
```

The [least-squares fit](docs/reconstruction.md) is a square with center
`[0.025, 0]` and radius `1.025`, up to rounding. Each entry in
`vertices` matches the input point at the same index. Use `cyclic_order`
to trace the fitted polygon counterclockwise.

`l2_error` is the Euclidean norm of all vertex errors. `max_error` is
the largest individual distance. Both use the original coordinate units.
