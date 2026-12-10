# Can a Program Choose Fairly? Auditing an AI-Written Separation in Logic

*Dr. Brent Allen Jensen, Radical Blueprinting Research*

> All source papers are unrefereed preprints. This audit is automated triage, not verification of correctness.

Many everyday algorithms make arbitrary choices that do not affect their answer. Gaussian elimination picks a pivot; a graph search picks a starting vertex. On a computer this is harmless, because memory gives every object an address and therefore an order. In descriptive complexity, where we ask which questions a logic can express on unordered structures, arbitrary choice is exactly what is forbidden. Choiceless polynomial time with counting, or CPT, builds sets, counts them, and runs in polynomial time, but it may never pick one element out of a crowd of identical-looking elements.

Witnessed symmetric choice, introduced by Lichter and Schweitzer, offers a compromise. A program may pick an element, but only if it also proves, with explicit automorphisms, that every candidate looks the same. Whether this makes the logic strictly more powerful was posed as an open question.

A September 2026 preprint in OpenAI's Math Release collection claims to answer it: yes. I read all nine sections and built an audit package around it.

## The construction

The paper builds pairs of large three-dimensional grid structures over the field with three elements. Each edge of the grid carries states, and each vertex carries the locally consistent combinations of its neighbouring states. One structure in each pair has total "charge" zero, and the other has charge one. A short parity count shows that the first has a globally consistent assignment and the second has none.

A witnessed-choice program can pick edge states one at a time. Each pick is certified by two explicit symmetries: a translation on a few faces, and a circulation around a cycle in a spanning tree. After all the picks, a simple elimination test sees whether they extend to a full solution. That separates the pair.

For CPT the paper argues the reverse. Every object a polynomial-time CPT computation builds is fixed by a short list of atoms, the two structures look identical to counting logic of moderate width, and a transfer theorem extends this to sets of every rank. For large enough grids, no CPT sentence can tell the pair apart.

## What I checked

No code came with the paper, so I wrote an independent verifier. At the smallest grid size it builds both structures in full, 55,404 atoms each, and runs the paper's sentence from the raw relations alone. It recovers the grid, finds the ordering tuples, computes candidate sets, builds the certifying symmetries, and runs the final test. The zero-charge grid passes, and the unit-charge grid fails, on every parameter and path I tried. The script also checks the group law, the automorphism action, and the combinatorial lemmas behind the lower bound on grids up to side 7. All 100 checks passed. A deliberately broken variant of the symmetry fails, as it should.

## What I could not check

The lower bound is about every possible CPT sentence, and it only applies at enormous sizes. For sample parameters, the inequalities first hold at grid sides above 10^51. No computer can reach that, so the key steps need a human reader. My report ranks them. The top item is Lemma 9.2, which describes any CPT computation by a counting formula of fixed width. The paper itself calls this the new ingredient. Second is fidelity to the exact Lichter and Schweitzer definitions, since the theorem is relative to them.

## Why this matters

AI systems are now writing technical mathematics faster than specialists can referee it. The useful response is neither trust nor dismissal. It is triage: rebuild what can be rebuilt, run what can be run, and point expert attention at the steps no computer can reach.

The report, the verifier, and the dependency graph are open. If you work on choiceless computation, Lemma 9.2 is where your reading would count most.

*Report, code, and data: see the Zenodo record and GitHub repository linked from radicalblueprintingresearch.org. ORCID 0009-0007-1004-0742.*
