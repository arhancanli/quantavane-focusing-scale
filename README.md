# The regularity scale of the focusing step in semiclassical gravity

**Arhan Canli** (Quantavane). Preprint, 24 December 2026, version 1.1: `paper/main.tex`, `paper/main.pdf`. Not peer reviewed.

## The question
Light rays that leave a surface at a right angle and converge keep converging until a focal point, if R_ab k^a k^b ≥ 0 for all null k. This is one step in the proofs of singularity theorems. Quantum fields violate the condition, and the step can fail. On which length scale L must a solution of the semiclassical Einstein equation be regular along a light ray, so that a negative expansion stays negative until a focal point?

Without quantum fields the equation gives R_ab k^a k^b = 0 for null k, so the step holds on every scale and there is no question. In Minkowski space with the vacuum every scale is allowed.

## What was known before
- **R. Bousso, S. W. Hawking** ([hep-th/9709224](https://arxiv.org/abs/hep-th/9709224), Section 4.4): a push from the radiation makes the spheres of a nearly Nariai spacetime leave their equilibrium. This is the mechanism of case (N) of Theorem 2.
- **E.-A. Kontou** ([2605.14798](https://arxiv.org/abs/2605.14798)): in semiclassical gravity a trapped surface alone does not ensure focusing, and focal points follow from bounds on averages. For such bounds see also C. J. Fewster and G. J. Galloway ([1012.6038](https://arxiv.org/abs/1012.6038)) and C. J. Fewster and E.-A. Kontou ([1907.13604](https://arxiv.org/abs/1907.13604)).
- **C. J. Fewster, T. A. Roman** ([gr-qc/0209036](https://arxiv.org/abs/gr-qc/0209036)): the inequality for the energy along light rays, averaged along timelike curves, on which Theorem 6(a) rests; and that there is no lower bound along a finite piece of a light ray.
- **B. Freivogel, D. Krommydas** ([1807.03808](https://arxiv.org/abs/1807.03808)) and **J. R. Fliss, B. Freivogel, E.-A. Kontou** ([2111.05772](https://arxiv.org/abs/2111.05772)): averages along one and over two null directions. The bound in the proof of Theorem 6(a) has their form, with a length that comes from smoothness in the place of a cutoff. Squeezed states that reach such a bound with a cutoff, up to a number: J. R. Fliss and B. Freivogel ([2108.06068](https://arxiv.org/abs/2108.06068)).
- Our paper on [singularity theorems](https://github.com/arhancanli/quantavane-semiclassical-singularities), version 3.3.1: the scale κ^(1/5) θ₀^(−3/5) for trapped surfaces, and κ^(2/9) θ₀^(−5/9) for scalar fields in spherical symmetry, with other hypotheses and another conclusion.
- Our paper on [collapse](https://github.com/arhancanli/quantavane-semiclassical-collapse): the solutions of Theorem 2 exist by Theorem 5 of that paper, and the construction in Theorem 8 uses its Lemmas 7 and 12 to 14. They are quoted and not proved again.

## What this paper proves
Let κ = GN, N the number of fields, let the expansion at the start be at most −θ₀ < 0, and let κθ₀² be small.
1. **Theorem 1.** Up to logarithms, regularity on the scale L ≥ C κ^(1/5) θ₀^(−3/5) along the light ray suffices: the expansion stays negative until a focal point. With a transversal Killing field that is bounded on this scale, L ≥ C κ^(1/4) θ₀^(−1/2) suffices.
2. **Theorem 2.** L ≥ C κ^(1/3) θ₀^(−1/3) does not suffice, for any C. There are solutions near the horizon of a Schwarzschild black hole, with Λ = 0, and near the Nariai metric, in which the light from a trapped sphere begins to spread before any focal point. These spheres are nearly marginal: in units of their radius θ₀ is of the order κ.
3. **Corollary 3.** Write the scale as θ₀^(−1) (κθ₀²)^α, up to constants and logarithms. The supremum of the exponents α for which the step holds lies between 1/5 and 1/3, also for Λ = 0, in spherical symmetry and with light that leaves an orbit of the rotations.

Added in version 1.1:

4. **Theorem 8 and Corollary 9.** For all solutions and all surfaces the supremum lies between 1/5 and **1/4**. For each α > 1/4 there are exact solutions near flat space, with Λ = 0, scalar fields and a spherically symmetric metric, that are regular on the scale with this α, times any constant and any power of the logarithms, and in which the light from a small spacelike disc begins to spread before any focal point. The disc is not closed. For orbits of the rotations 1/3 remains.
5. **Theorem 6.** Where 1/4 comes from: for free fields in flat space with a stress tensor that is smooth on the scale L, the most negative energy along a light ray, of any length, is, times G, of the order κ^(1/2) L^(−2). A state in closed form reaches this order; its stress tensor is a polynomial of degree two in the coordinates.
6. **Theorem 16.** For scalar fields in spherical symmetry, under the hypotheses of Theorem 40 of the paper on singularity theorems, the step holds with 2/9, and the light ray is shorter than (2 + 7δ)/θ₀ for each δ > 0. The number 2 is the best one.
7. **Proposition 7.** Smoothness on the scale L and energy inequalities on pieces of a length up to L, the two facts behind Theorem 1(a), never give more than 1/5.

For the vacuum of flat space, for a thermal state and for classical radiation the condition R_ab k^a k^b ≥ 0 holds, and none of this is needed. One squeezed mode alone has the negative energy, but not the smoothness.

## What it does not prove
- The exponent belongs to one local step of a method. It is not a critical exponent of a singularity theorem. The light rays in the solutions of Theorems 2 and 8 are followed only over a length much less than 1/θ₀. They contradict neither the theorem with 1/5 nor the one with 2/9, and they do not limit the exponents in these theorems.
- The exponent between 1/5 and 1/4 is not determined, and for orbits of the rotations not between 1/5 and 1/3 (2/9 and 1/3 under the conditions on the radius in Theorem 16).
- The disc in Theorem 8 is not a closed trapped surface.
- The regions are compact and cut off by hand. Nothing is said about later times, an exterior, evaporation or collapse. Metric and state are fitted to each other; this is no initial value problem.
- No constant is computed, except in the closed form of Theorem 6(b).

## Programs
Python 3.9 or newer with numpy and sympy. Each program ends with one line `RESULT ALL CHECKS PASSED`, or with `RESULT CHECKS FAILED` and exit code 1, and takes a few seconds. No step of a proof rests on them. A control is a wrong formula or a changed example that has to be rejected.
`programs/focusing.py`:
- F1 to F3: the powers of κ and θ₀ in the estimates, exact. F4, F5: the four scales, and their size in Theorem 2, exact. F6: the numbers in Sections 1.4 and 1.5.
- G1, G2: the Riccati lemma on examples.
- H1, H2: the Kruskal metric. H3 to H5: the Nariai metric and the homogeneous solutions of the linear equations near it. H6: the equation for the change of the radius. Exact.
- I1: the expansion along a light cone with a prescribed source, floating point.

`programs/flatstate.py`, floating point:
- Part 1: norm, constants, positivity and stress tensor of the state in Theorem 6(b), and an energy inequality that it has to satisfy.
- Part 2: the waves of Section 6 in one curved metric, for three wave lengths w: their gradient vanishes at the centre, the stress tensor has the size w^(−6) and stays smooth.

## Search for earlier work
What was searched, what was not, and what was read only in part or as an abstract, is said at the end of Section 1.7 of the paper. For Theorem 8, which was found later, only lists of about 80 titles and five abstracts were read; it was not found there. No statement on priority is made.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`). Contact: arhan@quantavane.com
