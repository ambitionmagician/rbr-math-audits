# RBR Audit: Zero-Plane Rigidity for Einstein Four-Manifolds

Radical Blueprinting Research (RBR) audit tooling for the OpenAI Math Release preprint
*Zero-Plane Rigidity for Einstein Four-Manifolds* (OpenAI, October 4, 2026).

> **All source papers are unrefereed preprints. This audit is automated triage, not verification of correctness.**

The package contains two runnable scripts and their saved outputs:

| File | What it does |
|---|---|
| `scripts/independent_certificates.py` | Exact SymPy re-derivation of every finite claim in the paper's certificate layer (93 checks). It does not import or reuse the authors' `verify.py`, `polynomial.py` or `results.json`. |
| `scripts/lemma_graph.py` | Shared RBR LaTeX lemma-graph parser. Builds the statement dependency graph and the citation map of any amsthm paper. |
| `outputs/` | Saved results from the runs reported in the audit (JSON, text log, DOT, Mermaid, CSV, PNG). |

## Install

Python 3.10 or newer.

```bash
python -m pip install sympy numpy matplotlib networkx
```

`independent_certificates.py` needs SymPy and NumPy. `lemma_graph.py` needs only the standard library, plus Matplotlib and NetworkX for `--png`.

## Usage

```bash
# all checks (about 17 s on a laptop-class CPU)
python scripts/independent_certificates.py --json outputs/independent_results.json

# a subset: topology, models, volume, moment, scalar, algebra, potential, triangles, curvature
python scripts/independent_certificates.py --only volume,moment

# dependency graph of a paper (main file with \input tree, or section files in order)
python scripts/lemma_graph.py path/to/paper.tex --json graph.json --dot graph.dot \
    --mermaid graph.mmd --csv edges.csv --png graph.png
python scripts/lemma_graph.py sections/*.tex --json graph.json --no-prose
```

The paper's source is not redistributed here. Download it from
`github.com/openai/math/tree/main/preprints/Zero-Plane-Rigidity-for-Einstein-Four-Manifolds-October-4-2026`.
The released main file expects `sections/` and `figures/` folders next to it.

Exit status of `independent_certificates.py` is 0 only when every check passes.

## Example output

```
[PASS] integer case (Prop 4.8): only (chi,|tau|)=(5,1) survives chi<7, |tau|/chi<4/15, parity
[PASS] volume deficit (Sec 4): rows sum > 163/2000 > 2/25 > 3/40  (sum ~ 0.08156411)
[PASS] moment obstruction (Lemma 4.7): P_-: degree 22 on [0,37/100], least coefficient matches printed value and > 1  (least ~ 1.169098)
[PASS] matrix and boundary certificates (Lemma A.3): B on CBE: N=10, zeros=2, diag >= 13/100, det >= 4
[PASS] potential F (Lemma A.4): f_0(n) matches the printed polynomial
[PASS] [float] curvature algebra (Lemma 2.1): the lemma's simple 2-form (I_s+J_t)/2 is rank 2 and attains 1-(x+y)/2
{"checks": 93, "passed": 93, "failed": 0, "seconds": 17.2, "sympy": "1.14.0", "python": "3.12.16"}
```

```
lemma_graph.py paper.tex ...
{"statements": 34, "edges": 68, "cited_keys": 22, "imports_inside_statements_or_proofs": 20}
```

## What was checked, and what was not

Checked exactly: the integer reduction in Prop 4.8, Euler and signature identities on S^4, CP^2 and S^2 x S^2, every volume-deficit row and constant in Section 4, all moment-obstruction certificates in Lemma 4.7 (including the printed least coefficients of P+ and P-), the scalar certificates of Lemma A.2, matrix (11), the sigma-derivative in (21), the axial O(t^2) behaviour of the multiplier, the f_0 to f_4 expansion and Bernstein bounds of Lemma A.4, and the nine triangle certificates of Lemma A.3 with their zero patterns. Triangle coefficients are computed by homogenization, a different route from the paper's closed-form sum.

Checked in floating point only (labelled `[float]`): Lemma 2.1 in an explicit quaternionic model, a sample of the sine minorant, and the true value of the volume integral.

## Limitations

- These scripts test the finite arithmetic layer only. They do not test whether the certified polynomials are the right ones for the geometric argument, nor any analytic step (weak norm equation, volume comparison, Hessian decomposition, zero-set limit). See the audit report, Section 7, for the ranked list of steps a human should check first.
- `lemma_graph.py` is regex based. It does not expand user macros. Edges from running prose (`where = "prose"`) are attributed to the preceding statement and can include forward pointers. Logical dependencies that the source does not write as `\ref` are not found.
- The external theorems cited by the paper were not re-read at source.

## Citation

Source paper (its own BibTeX):

```bibtex
@misc{OAI:Zero-Plane-Rigidity-for-Einstein-Four-Manifolds-October-4-2026,
  author = {{OpenAI}},
  title = {{Zero-Plane Rigidity for Einstein Four-Manifolds}},
  howpublished = {OpenAI Math Release preprint
                  \href{https://github.com/openai/math/blob/main/preprints/Zero-Plane-Rigidity-for-Einstein-Four-Manifolds-October-4-2026/einstein-boundary.pdf}{OAI:Zero-Plane-Rigidity-for-Einstein-Four-Manifolds-October-4-2026}},
  year = {2026}
}
```

This audit package: see `CITATION.cff`.

Dr. Brent Allen Jensen, Radical Blueprinting Research, radicalblueprintingresearch.org, ORCID 0009-0007-1004-0742.
