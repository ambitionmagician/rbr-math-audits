# RBR Audit: Witnessed Symmetric Choice vs. CPT with Counting

Radical Blueprinting Research (RBR) audit tooling for the OpenAI Math Release preprint
*Witnessed symmetric choice is strictly stronger than choiceless polynomial time with counting*
(OpenAI, September 24, 2026).

> **All source papers are unrefereed preprints. This audit is automated triage, not verification of correctness.**

No code was released with the paper. Everything here is an independent re-implementation from the printed definitions.

| File | What it does |
|---|---|
| `scripts/wsc_grid_checks.py` | Builds the charged grid structures of Section 3 and checks 100 finite claims, including an end-to-end relational run of the Section 4 witnessed-choice sentence on the full L = 2 pair (55,404 atoms each). |
| `scripts/lemma_graph.py` | Shared RBR LaTeX lemma-graph parser (same file as earlier RBR audits). |
| `outputs/` | Saved results (JSON, text log) and the dependency graph (JSON, DOT, Mermaid, CSV, PNG). |
| `RBR_Audit_WSC-vs-CPT.pdf` | The audit report. |

## Install

Python 3.10 or newer.

```bash
python -m pip install numpy matplotlib networkx
```

`wsc_grid_checks.py` needs only NumPy. `lemma_graph.py` needs the standard library, plus Matplotlib and NetworkX for `--png`.

## Usage

```bash
# everything (about 35 s)
python scripts/wsc_grid_checks.py --json outputs/wsc_results.json

# selected groups: geometry, heisenberg, sentence, linear, support, boundary, constants
python scripts/wsc_grid_checks.py --only sentence,heisenberg --seed 7

# dependency graph from the paper's source tree (main.tex with sections/ and figures/)
python scripts/lemma_graph.py path/to/main.tex --json graph.json --dot graph.dot \
    --mermaid graph.mmd --csv edges.csv --png graph.png
```

The paper's source is not redistributed. Download it from
`github.com/openai/math/tree/main/preprints/Witnessed-symmetric-choice-is-strictly-stronger-than-choiceless-polynomial-time-with-counting-September-24-2026`.

Exit status is 0 only when every check passes.

## Example output

```
[PASS] heisenberg: L=2 b0: random h_(a,k) #1 is an automorphism (block bijections, images are configurations, Z_delta on every 7th row of pairs; Prop 3.3)
[PASS] sentence: L=2 b0: tree-elimination output = True on every tested parameter and path (Lemma 4.1, Thm 5.5)
[PASS] sentence: L=2 b1: tree-elimination output = False on every tested parameter and path (Lemma 4.1, Thm 5.5)
[PASS] linear: L=6: any non-tree scalar selection extends for b0 and never for b1 (Thm 5.5, scalar part)
[PASS] support: L=5: Lemma 6.2 support bound |supp r| <= L t (stated: <= 2 L t)  (max |supp r|/(L t) = 0.629)
[PASS] constants: Lemma 7.2: first L where the counting bound in its proof rules out all-small components  (L >= 11,448,076 (about 1.14e+07); check monotone beyond)
{"checks": 100, "passed": 100, "failed": 0, "seconds": 33.2, "seed": 20261210, "python": "3.12.16", "numpy": "2.5.5"}
```

```
lemma_graph.py main.tex ...
{"statements": 31, "edges": 60, "cited_keys": 20, "imports_inside_statements_or_proofs": 18}
```

## What is checked

- **geometry (26):** face boundaries, local bounds, the size formula of Lemma 3.1 against a closed form, the bounds on N_L, dim K.
- **heisenberg (20):** associativity and the commutator formula; on the full L = 2 structures for both charges, random h_(a,k) are block bijections that map configurations to configurations and preserve every Z_delta; the homomorphism property; faithfulness; and a control in which removing the correction term breaks the check.
- **sentence (18):** at L = 2, from the relations alone: block recovery and Check(A), resolving 4-tuples (2,688 of 4,096), face matching and baseEq (Lemma 5.2), candidate sets (eq 5.3), the origin labelling of the cycle relation, witnesses g = h_(0,k) o h_(a,0) for up to 400 candidate pairs per step, and the tree-elimination output (true for b0, false for b1) on six parameter tuples.
- **linear (9):** the scalar part of Theorem 5.5 for L = 3 to 6, Lemma 5.4, and the partial-flow criterion of Lemma 7.4.
- **support (18):** the three-stage construction of Lemma 6.2 for L = 2 to 7 and the rank claim inside Prop 6.3.
- **boundary (3):** Lemma 7.1, exhaustive at L = 2 and sampled at L = 3 and 4.
- **constants (6):** B, block bounds, and the grid sizes at which the inequalities of Lemma 7.2 and Corollary 7.6 first hold for sample (q, m).

## Limitations

- Relational checks run only at L = 2: N_3 is about 6.9 x 10^13 atoms.
- Several checks sample rather than enumerate. The seed is fixed for reproducibility.
- Nothing here tests the lower bound for arbitrary CPT sentences (Lemma 9.2, Prop 6.3 at the theorem level, Theorem 8.1). The lower bound is asymptotic, with thresholds above 10^51 for the sample parameters.
- The legality of the sentence is relative to the Lichter and Schweitzer v3 definitions, which were not re-read.
- `lemma_graph.py` is regex based and does not expand macros.

## Citation

Source paper (its own BibTeX):

```bibtex
@misc{OAI:Witnessed-symmetric-choice-is-strictly-stronger-than-choiceless-polynomial-time-with-counting-September-24-2026,
  author = {{OpenAI}},
  title = {{Witnessed symmetric choice is strictly stronger than choiceless polynomial time with counting}},
  howpublished = {OpenAI Math Release preprint
                  \href{https://github.com/openai/math/blob/main/preprints/Witnessed-symmetric-choice-is-strictly-stronger-than-choiceless-polynomial-time-with-counting-September-24-2026/paper.pdf}{OAI:Witnessed-symmetric-choice-is-strictly-stronger-than-choiceless-polynomial-time-with-counting-September-24-2026}},
  year = {2026}
}
```

This audit package: see `CITATION.cff`.

Dr. Brent Allen Jensen, Radical Blueprinting Research, radicalblueprintingresearch.org, ORCID 0009-0007-1004-0742.
