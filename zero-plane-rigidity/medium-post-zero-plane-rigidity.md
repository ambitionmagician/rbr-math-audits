# One Flat Plane: Auditing an AI-Written Proof About Einstein Four-Manifolds

*Dr. Brent Allen Jensen, Radical Blueprinting Research*

> All source papers are unrefereed preprints. This audit is automated triage, not verification of correctness.

In October 2026, OpenAI's Math Release collection added a preprint called *Zero-Plane Rigidity for Einstein Four-Manifolds*. Its claim is easy to state and hard to prove. Take a closed four-dimensional space whose Ricci curvature is a positive constant multiple of the metric, and whose sectional curvature is never negative. If even one tangent plane anywhere is perfectly flat, the paper says the space is, up to covering, exactly the product of two equal round spheres.

The product of spheres is the obvious example. Planes inside one sphere curve; planes that take one direction from each sphere are flat. The paper argues that nothing else can have a flat plane. As a corollary it claims a full classification: under these curvature conditions, the universal cover is the round four-sphere, the complex projective plane, or that product. If it holds up, that is a significant statement in Riemannian geometry, and that is exactly why it deserves careful reading rather than applause or dismissal.

## What I did

I read all seven sections and the appendix in full, then built a package meant to help a human referee spend their time well.

First, I ran the authors' own checker. It passed: 53 identities, 21 interval certificates, 12 triangle certificates, and 24 exact values, with file hashes matching the release manifest.

Second, I wrote an independent checker that never touches the authors' code. It rebuilds every polynomial from the formulas printed in the paper and tests them in exact rational arithmetic. For the triangle certificates it uses a different algorithm (homogenization) than the paper's closed-form formula, so agreement is a real cross-check. It ran 93 checks and all 93 passed, including the long exact fractions the paper prints as least coefficients. It also confirms that the only topological case the volume argument leaves open is Euler characteristic 5 with signature plus or minus 1, which the paper then rules out.

Third, I wrote a reusable parser that reads a LaTeX paper and extracts which lemma uses which. For this paper it found 34 numbered statements and 68 reference edges, and it showed two places where a logical dependency is used but not cited in the source.

## What the checks do and do not mean

The proof has two layers. One is finite arithmetic: polynomial inequalities certified by Bernstein coefficients. That layer now has two independent confirmations. The other layer is geometry and analysis: representation theory of curvature derivatives, a volume comparison along geodesics, and a limit argument at points where one curvature block vanishes. No script can confirm that layer. A correct certificate attached to the wrong polynomial would still pass.

So the audit ends with a ranked list of where to check first:

1. The limit at the end of Section 6, which extends the pointwise estimates to points where one Weyl block vanishes and the other sits on the boundary of the curvature cone. This is the genuinely new step relative to the companion paper.
2. The Hessian decomposition in Section 5, where many representation-theoretic constants combine.
3. The volume comparison in Section 4, which carries the key constant 3/40. The certified margin is about 0.0816.

## Why this matters

AI systems are now producing long, technical manuscripts faster than referees can read them. OpenAI itself describes these as raw research data. The useful response is neither trust nor suspicion. It is triage: confirm what can be confirmed mechanically, and point human attention at what cannot.

The full report, the scripts, and the saved outputs are open. If you work in four-dimensional geometry, item one on that list is where your expertise would count most.

*Report, code, and data: see the Zenodo record and GitHub repository linked from radicalblueprintingresearch.org. ORCID 0009-0007-1004-0742.*
