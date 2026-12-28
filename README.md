# Higher periods in outer symplectic billiards

Qian Peng and Peiwei Wu · December 29, 2026  
Corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Preprint](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff) · [Repository](https://github.com/zxcipo753/higher-period-symplectic-outer-billiards-periodic-measure-zero)

The phase space is the open exterior of a strictly convex body in dimension $d=2n\ge4$. Write $\mathcal P_q$ for the points of **least** period $q$ under positive characteristic reflection. The full fixed set of $T^q$ includes shorter periods dividing $q$. The volume estimates use the full exterior error set $U_q(\epsilon)=\{X\notin K:|T^q X-X|\le\epsilon\}$.

**Open question.** For an arbitrary smooth strictly convex body and a prescribed constant symplectic form, must $\mathcal P_q$ have zero volume at every $q\ge5$? The general case remains open, beginning with five steps.

## Results for one table

- **Four steps (Theorem B, Section 2).** The four-periodic set of a strictly convex $C^1$ body embeds in $S^{d-1}$ and has empty interior. A locally Lipschitz normal suffices for nullity. At $C^2$ the kernel of the full linearized incidence has dimension at most $d-1$ even at singular markings. The periodic set has finite $\mathcal H^{d-1}$ measure and $\operatorname{vol} U_4(\epsilon)=O(\epsilon)$. The standard ball attains both orders.
- **Analytic comparison (Theorems D and E, Sections 7 and 9).** A regular primitive return cannot be flat if all but one contact occurrence match complete analytic bodies, which may differ. For $q\ge5$ one may omit two occurrences if the others match analytic points of one common smooth strictly convex body, analytic off a closed $\mathcal H^{d-2}$-null set. Matching means equality of oriented graph Taylor series at the actual points.
- **Full fixed sets (Section 10).** A connectedness condition on the complement of a surface-null nonanalytic set suffices for nullity. On a globally analytic table, for each $q\ge4$, the full fixed set is a finite union of Lipschitz images of bounded sets of dimension at most $d-1$ and near-return volume is $O(\epsilon^\eta)$ for some $\eta>0$. For a fixed odd prime $q\ge5$ and the standard form, smooth strictly convex changes of the unit ball confined to two sufficiently small neighborhoods retain the finite parametrization and give $O(\epsilon)$ volume. The allowed neighborhoods can depend on $q$.
- **Varying only the form (Theorems F and G, Section 11).** For any fixed smooth table, almost every form gives simultaneous nullity at all odd $5\le q<d$, including $q=5$ in every even dimension at least six. If no tangent line has infinite order of contact, then $\dim_H\mathcal P_q\le q-1$ in that range outside a set of forms of dimension at most $M-1$, where $M=d(d-1)/2$. For each such period the forms admitting positive volume have dimension at most $M-(d-q+1)$.

## Perturbations, sharpness and detection

Theorem A gives one even real analytic direction $g$ per dimension. For every smooth strictly convex table with reciprocal radial function $f$, there is a set $E(f)$ of packing dimension zero such that for every admissible $t\notin E(f)$ and every constant symplectic form $\omega$,

$$\dim_H\bigcup_{q\ge4}\mathcal P_q(f+tg,\omega)\le d-1.$$

The same exceptional set works for all forms. The union over periods is taken separately for each form and includes singular itineraries. Every $t\ge0$ is admissible. **The theorem does not guarantee the conclusion at $t=0$.** At most countably many admissible parameters give positive phase volume for some form.

Sections 3–6 compare two independently chosen contact jets. For each fixed $q\ge4$, outside a closed exceptional set of locally zero upper box dimension, some finite jet detects every regular primitive return of that period, locally uniformly in the smooth gauge and simultaneously for all forms.

Theorem C constructs a single positively curved table in each dimension with $\dim_H\mathcal P_q=d-1$ and a primitive orbit of maximal affine span $\min(d,q-1)$ for every $q\ge4$ under the standard form. The two properties can be realized by different orbits. Section 12 constructs a table for each prescribed $q\ge5$ where the displacement vanishes through degree $q-2$ despite finite-order detection at all periods. The construction varies the table with $q$.

## Reproduction

Run the following commands in this directory with Tectonic and Python 3.8 or later. The Python checks use only the standard library and run offline.

```sh
tectonic main.tex
python3 -I -B verify.py
```

The verifier uses exact arithmetic. It tests a sufficient subsystem of the first-order symbol at one test covector per example, using one kernel vector and one pairing per deficient contact. Other checks cover marking differentials, translations, finite counting and separation inequalities, interpolation, and singular inputs of a finite-type quartic body.

| Dimension | Sphere nullity | Singular fourth-power ball nullity | Mixed linear data nullity |
| --- | --- | --- | --- |
| 4 | 3 | 2 | 0 |
| 6 | 5 | 4 | 0 |
| 8 | 7 | 6 | 0 |

These are four-step matching matrices. The mixed data are local linear examples with no global realization assumed. The script compares free skew-product coefficients for chains through length 20 and even midpoints through length 22. It enumerates 4,500 signed block lists for $4\le q\le48$, tests inverse ball rotations through 16 steps, and checks 30 form-variation rank patterns and four oblique support pairings.

For $d=4,6,8$ and $q=4,5,6$, cyclotomic calculations check primitive orbits, Fourier sums, lifted contact data and affine dimensions. The script also checks the radial derivative at the second cut for both period-five windings and every split, resonance and angular sums at periods five and six, and the uncorrected five-step cubic displacement over $\mathbb Q(\sqrt5)$.

These finite checks do not establish the general geometric results. The manuscript proves the symbol and jet bounds, analytic continuation, dimension and volume estimates, smooth convergence and higher-order corrections.
