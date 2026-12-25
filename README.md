# The regularity scale of the focusing step in semiclassical gravity

**Arhan Canli** (Quantavane). Preprint, 26 December 2026, version 2.1: `paper/main.tex`, `paper/main.pdf`. Not peer reviewed.

## The question
Light rays that leave a surface at a right angle and converge keep converging until a focal point, if R_ab k^a k^b ≥ 0 for all null k. This is one step in the proofs of singularity theorems. Quantum fields violate the condition, and the step can fail. On which length scale L must a solution of the semiclassical Einstein equation be regular along a light ray, so that a negative expansion stays negative until a focal point?

Without quantum fields the equation gives R_ab k^a k^b = 0 for null k, so the step holds on every scale and there is no question. In Minkowski space with the vacuum every scale is allowed.

## What was known before
- **R. Bousso, S. W. Hawking** ([hep-th/9709224](https://arxiv.org/abs/hep-th/9709224), Section 4.4): a push from the radiation makes the spheres of a nearly Nariai spacetime leave their equilibrium. This is the mechanism of case (N) of Theorem 2.
- **E.-A. Kontou** ([2605.14798](https://arxiv.org/abs/2605.14798)): in semiclassical gravity a trapped surface alone does not ensure focusing, and focal points follow from bounds on averages. For such bounds see also C. J. Fewster and G. J. Galloway ([1012.6038](https://arxiv.org/abs/1012.6038)) and C. J. Fewster and E.-A. Kontou ([1907.13604](https://arxiv.org/abs/1907.13604)).
- **C. J. Fewster, T. A. Roman** ([gr-qc/0209036](https://arxiv.org/abs/gr-qc/0209036)): the inequality for the energy along light rays, averaged along timelike curves, on which Theorem 6(a) rests; and that there is no lower bound along a finite piece of a light ray.
- **B. Freivogel, D. Krommydas** ([1807.03808](https://arxiv.org/abs/1807.03808)) and **J. R. Fliss, B. Freivogel, E.-A. Kontou** ([2111.05772](https://arxiv.org/abs/2111.05772)): averages along one and over two null directions. The bound in the proof of Theorem 6(a) has their form, with a length that comes from smoothness in the place of a cutoff. Squeezed states that reach such a bound with a cutoff, up to a number: J. R. Fliss and B. Freivogel ([2108.06068](https://arxiv.org/abs/2108.06068)).
- **C. J. Fewster, K. D. Olum, M. J. Pfenning** ([gr-qc/0609007](https://arxiv.org/abs/gr-qc/0609007)): the averaged null energy condition along a light ray with a flat tube around it whose causal structure is not changed from outside. **N. Graham, K. D. Olum** ([0705.3193](https://arxiv.org/abs/0705.3193)): the condition should be asked only of achronal light rays.
- **E.-A. Kontou and K. D. Olum** ([1212.2290](https://arxiv.org/abs/1212.2290), [1410.0665](https://arxiv.org/abs/1410.0665), [1507.00297](https://arxiv.org/abs/1507.00297)): curved tubes, and windows near an achronal light ray that are boosted until they are long in the affine parameter. Sections 8 to 11 take this frame from these papers. The absolute energy inequality in curved spacetime is due to **C. J. Fewster and C. J. Smith** ([gr-qc/0702056](https://arxiv.org/abs/gr-qc/0702056)).
- **D. J. Rivera** ([Zenodo 24575876](https://doi.org/10.5281/zenodo.24575876)): at the throat of a wormhole energy inequalities for sampling times much longer than the radius of curvature decay only like τ⁻². In our windows only the affine length is large, not the proper time.
- Our paper on [singularity theorems](https://github.com/arhancanli/quantavane-semiclassical-singularities), version 3.3.1: the scale κ^(1/5) θ₀^(−3/5) for trapped surfaces, and κ^(2/9) θ₀^(−5/9) for scalar fields in spherical symmetry, with other hypotheses and another conclusion.
- Our paper on [collapse](https://github.com/arhancanli/quantavane-semiclassical-collapse): the solutions of Theorem 2 exist by Theorem 5 of that paper, the construction in Theorem 8 uses its Lemmas 7 and 12 to 14, and the one in Theorem 21 its Theorem 5 and Lemmas 13, 17 and 18. They are quoted and not proved again.

## What this paper proves
Let κ = GN, N the number of fields, let the expansion at the start be at most −θ₀ < 0, and let κθ₀² be small.
1. **Theorem 1.** Up to logarithms, regularity on the scale L ≥ C κ^(1/5) θ₀^(−3/5) along the light ray suffices: the expansion stays negative until a focal point. With a transversal Killing field that is bounded on this scale, L ≥ C κ^(1/4) θ₀^(−1/2) suffices.
2. **Theorem 2.** L ≥ C κ^(1/3) θ₀^(−1/3) does not suffice, for any C. There are solutions near the horizon of a Schwarzschild black hole, with Λ = 0, and near the Nariai metric, in which the light from a trapped sphere begins to spread before any focal point. These spheres are nearly marginal: in units of their radius θ₀ is of the order κ.
3. **Corollary 3.** Write the scale as θ₀^(−1) (κθ₀²)^α, up to constants and logarithms. The supremum of the exponents α for which the step holds lies between 1/5 and 1/3, also for Λ = 0, in spherical symmetry and with light that leaves an orbit of the rotations.

Added in version 1.1:

4. **Theorem 8 and Corollary 9.** For all solutions and all surfaces the supremum lies between 1/5 and **1/4**. For each α > 1/4 there are exact solutions near flat space, with Λ = 0, scalar fields and a spherically symmetric metric, that are regular on the scale with this α, times any constant and any power of the logarithms, and in which the light from a small spacelike disc begins to spread before any focal point. The disc is not closed. For orbits of the rotations see Theorem 21.
5. **Theorem 6.** Where 1/4 comes from: for free fields in flat space with a stress tensor that is smooth on the scale L, the most negative energy along a light ray, of any length, is, times G, of the order κ^(1/2) L^(−2). A state in closed form reaches this order; its stress tensor is a polynomial of degree two in the coordinates.
6. **Theorem 16.** For scalar fields in spherical symmetry, under the hypotheses of Theorem 40 of the paper on singularity theorems, the step holds with 2/9, and the light ray is shorter than (2 + 7δ)/θ₀ for each δ > 0. The number 2 is the best one.
7. **Proposition 7.** Smoothness on the scale L and energy inequalities on pieces of a length up to L, the two facts behind Theorem 1(a), never give more than 1/5.

Added in version 2.0, for scalar fields (Sections 8 to 12):

8. **Theorem 18.** For radial light rays in spherically symmetric solutions with global null coordinates the step holds with the exponent **1/4**, for all surfaces that are orthogonal to the ray, orbits or not, and there is a focal point before the length (2 + ε)/θ₀. The only condition on the radius is that the ray does not meet the centre. By Theorem 8 no exponent above 1/4 is possible in this class. So the best exponent there is exactly 1/4. Spacetimes with Cauchy surfaces S² × S¹ are excluded, because radial light can wind round the circle.
9. **Theorem 19 and Corollary 20.** For all light rays that have no timelike curve between two of their points and an embedded tube around them, whose width κ^(1/6) L^(2/3) is much smaller than L, the step holds with the exponent **5/22**. The same exponent appears in a version of Penrose's theorem in which such tubes are assumed.
10. **Theorem 21.** For light that leaves an orbit of the rotations no exponent above **3/10** suffices (before: 1/3). The examples are exact solutions near the horizon of a black hole whose radius is large compared with κ^(1/2). So for orbits in spacetimes with global null coordinates the best exponent lies between 1/4 and 3/10.
11. **Proposition 27**, the main tool: an energy inequality for windows along a light ray that are longer than the regularity scale, with a constant that grows with their length at most like a logarithm, as long as the tidal force along the ray is small compared with the inverse square of the length. Where it is not small, the shear or a positive R_ab k^a k^b focuses the ray (Lemma 31).

For the vacuum of flat space, for a thermal state and for classical radiation the condition R_ab k^a k^b ≥ 0 holds, and none of this is needed. One squeezed mode alone has the negative energy, but not the smoothness.

## What it does not prove
- The exponent belongs to one local step of a method. It is not a critical exponent of a singularity theorem. The light rays in the solutions of Theorems 2, 8 and 21 are followed only over a length much less than 1/θ₀. They contradict none of the theorems with 1/5, 2/9, 5/22 or 1/4, and they do not limit the exponents in the singularity theorems.
- For all solutions together the exponent between 1/5 and 1/4 is not determined. For scalar fields and rays with embedded tubes it is not determined between 5/22 and 1/4, and for orbits of the rotations not between 1/4 and 3/10 (1/5 and 3/10 if global null coordinates are not assumed, 2/9 and 3/10 under the conditions on the radius in Theorem 16).
- The embedded tube is a hypothesis on the ray. It is not derived from data on the surface, and it is not shown that it can be left out.
- Maxwell fields are covered by Theorem 1 only.
- The disc in Theorem 8 is not a closed trapped surface.
- The regions are compact and cut off by hand. Nothing is said about later times, an exterior, evaporation or collapse. Metric and state are fitted to each other; this is no initial value problem.
- No constant is computed, except in the closed form of Theorem 6(b).

## Programs
Python 3.9 or newer with numpy and sympy. Each program ends with one line `RESULT ALL CHECKS PASSED`, or with `RESULT CHECKS FAILED` and exit code 1, and takes a few seconds. No step of a proof rests on them. A control is a wrong formula or a changed example that has to be rejected.
`programs/focusing.py`:
- F1 to F3: the powers of κ and θ₀ in the estimates, exact. F4, F5: the six scales, and their size in Theorem 2, exact. F6: the numbers in Sections 1.4 and 1.5. F7: the powers in Section 1.5 (1) for the solutions of Theorems 8 and 21, exact.
- G1, G2: the Riccati lemma on examples.
- H1, H2: the Kruskal metric. H3 to H5: the Nariai metric and the homogeneous solutions of the linear equations near it. H6: the equation for the change of the radius. Exact.
- I1: the expansion along a light cone with a prescribed source, floating point.

`programs/longwindow.py` (version 2.0, numpy), floating point:
- Part 1: the bound of Proposition 27 for a plane wave whose curvature changes along the window, for four lengths: the formula of Section 10 against a sum over the solutions of the wave equation.
- Parts 2 and 3: the bound of Lemma 29 for the tail of the retarded solution, uniform in the length of the window, at first order in the curvature, for a spherically symmetric metric with a radial ray and for a metric that depends on two coordinates.

`programs/flatstate.py`, floating point:
- Part 1: norm, constants, positivity and stress tensor of the state in Theorem 6(b), and an energy inequality that it has to satisfy.
- Part 2: the waves of Section 6 in one curved metric, for three wave lengths w: their gradient vanishes at the centre, the stress tensor has the size w^(−6) and stays smooth.

## Changes in version 2.1
Version 2.1 (26 December 2026): sentences in Section 1.7 on the failure of the quantum focusing conjecture in its original form, with one reference (A. Shahbazi-Moghaddam, P. D. Tran, [arXiv:2612.39793](https://arxiv.org/abs/2612.39793)). No theorem, proof, number or program is changed.

## Changes since version 1.1
- Sections 8 to 12 are added: Theorems 18, 19, 21, Corollaries 20, 22, Proposition 27 and their proofs, and the program `longwindow.py`.
- The statements with the numbers 1 to 17 and their proofs are unchanged. The abstract, Sections 1.3 to 1.5, 1.7 and 1.8 and some remarks are brought up to date.
- Theorem 16 (exponent 2/9) is contained in Theorem 18 for spacetimes with global null coordinates. It is still our best statement for the other spherically symmetric spacetimes, for example with Cauchy surfaces S² × S¹.
- For orbits of the rotations the upper bound 1/3 is replaced by 3/10. Nothing in version 1.1 was found to be wrong.
- The number m₁ of derivatives in the definition of the regularity scale is larger than in version 1.1. It is not computed.

## Search for earlier work
What was searched, what was not, and what was read only in part or as an abstract, is said at the end of Section 1.7 of the paper. For Theorem 8, which was found later, only lists of about 80 titles and five abstracts were read; it was not found there. For version 2.0 about 210 titles, twelve abstracts or descriptions and parts of one paper were read, and one week of two arXiv lists was searched for key words; the statements of Section 8 were not found there. No statement on priority is made.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`). Contact: arhan@quantavane.com
