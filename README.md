# Shape Recognition

Could $n$ points in any order be the vertices of a regular $n$-gon?
Each measured point must lie less than $\varepsilon$ from a different vertex.

We use group actions to describe which vertex orders trace the boundary or
a regular star. A second method checks the radii and
[centered power sums](docs/invariants.md) without sorting the points.

## Check noisy points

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
