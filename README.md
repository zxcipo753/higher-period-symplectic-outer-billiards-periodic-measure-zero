# Higher periods in outer symplectic billiards

Qian Peng and Peiwei Wu · December 29, 2026  
Corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Preprint](main.pdf) · [LaTeX source](main.tex) · [Verification script](verify.py) · [Citation metadata](CITATION.cff) · [Repository](https://github.com/zxcipo753/higher-period-symplectic-outer-billiards-periodic-measure-zero)

## Results

Let $d=2n\ge 4$. The phase space is the exterior of a smooth strictly convex body, and $f$ is its reciprocal radial function about an interior point. Write $\mathcal P_q(f,\omega)$ for the points of least period $q$ under characteristic reflection for a constant symplectic form $\omega$.

- Theorem A constructs one even real analytic direction $g$ in each dimension. For every $f$, there is a set $E(f)$ of packing dimension zero such that for every admissible $t\notin E(f)$ and every $\omega$,

  $$\dim_H\bigcup_{q\ge4}\mathcal P_q(f+tg,\omega)\le d-1.$$

  The same exceptional set works for every form. The union over periods is taken for each form separately and includes singular itineraries. Every $t\ge0$ is admissible. At most countably many admissible parameters can give positive phase volume for some form.

- For each fixed $q\ge4$, a closed exceptional set has upper box dimension zero on every bounded interval. Outside it a single finite order detects all regular primitive returns of that period, uniformly over constant symplectic forms and locally in the smooth gauge.
- Theorem B proves the dimension bound at period four for every table. The differential at a regular four-periodic return cannot be the identity.
- Theorem C gives one positively curved table per dimension. For the standard form, each $q\ge4$ has a primitive orbit of maximal affine span $\min(d,q-1)$ and a periodic set of dimension exactly $d-1$. The spherical family giving equality and the lifted orbit giving maximal span need not coincide.
- Theorem D rules out flat regular returns when all but at most one contact occurrence admit the specified analytic continuations.

The parameter $t=0$ can be exceptional. Whether the primitive periodic set has zero volume for every smooth strictly convex table at each $q\ge5$ remains open. The paper treats least periods, so a three-periodic point contributes nothing even when the exponent of an iterate is divisible by three. The three-periodic results of [He](https://worldresearchstate.com/research/papers/WRS-P001182/v/1/), [Sharipova](https://arxiv.org/abs/2612.31983) and [Liu and Zhou](https://arxiv.org/abs/2612.41103), and the [planar preprint](https://doi.org/10.5281/zenodo.25226450), provide context only.

## Reproduction

Run from this directory with Tectonic and Python 3.8 or later. The verification uses only the Python standard library and runs offline.

```sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B verify.py
```

The script uses rational arithmetic for sample markings, translation variations, four-step area, curvature ranks and selected symbols. It tests the coefficient bounds for $d\in\{4,6,8,12,24\}$ and $q\in\{4,5,6,11,37\}$, a three-variable interpolation matrix and separation of the caps for $4\le q<k\le102$ with $q\le100$.

For the examples in Section 8 it uses exact cyclotomic arithmetic for closure, primitivity, contact directions, invariant levels and Fourier sums. It also computes both affine dimensions by elimination on the augmented real coordinate matrices.

| Least period | Ambient dimensions | Ellipsoid span | Lifted span |
| --- | --- | --- | --- |
| 4 | 4, 6, 8 | 2 | 3 |
| 5 | 4, 6, 8 | 4 | 4 |
| 6 | 4 | 4 | 4 |
| 6 | 6, 8 | 4 | 5 |

The final computations test the resonant linear return and angular sums from Section 9 at periods five and six. The general symbol argument, polynomial elimination, dimension estimates, continuation, convergence of the infinite construction and higher-order jet corrections are proved in the manuscript. The script neither constructs the comparison polynomial nor establishes the general theorems.

