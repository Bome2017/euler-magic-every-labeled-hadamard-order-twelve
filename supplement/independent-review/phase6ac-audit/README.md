# Independent audit of note 34 · Items 127–134

Private verification branch based on 807047d (private research repository, commit `807047d`, `hadamard-euler-targetC-priorities`). [Pinned note](inputs/notes/34_octonion_reduction_and_simple_spectrum.md) · [Handoff](inputs/handoff/codex_audit_phase6ac.md) · Accepted note 33 audit (private research repository, commit `ccf8fc9`, `phase6ab-audit`)

**Decision.** Theorem 34.1, Corollaries 34.2–34.3, Lemma 34.4 and Corollary 34.5 pass under the stated aligned-frame hypotheses. Step 7 needs a local correction. All 440 alleged degeneracies are now established over characteristic zero. Both counterexamples to the two readings of Conjecture 34.6 stand. Nothing here establishes universal frame selection.

## Proof ledger

| Item | Status | Finding |
|---|---|---|
| 127 | Proved | The eight normalized sign classes exhaust rank-one symmetric constant-diagonal blocks. Every curve component under the hypotheses is a line with one nonzero class or a scalar kernel line. No line mixes two classes. |
| 128 | Proved | The norm gradient detects the complement of the line space $E$. At each point of its projectivization, $\langle K\rangle\subseteq\Lambda_K\subseteq E$. This handles a rank drop without assuming the opposite containment. |
| 129 | Proved with repair | Compare the two affine zero cones via their common inverse image in $W$. Noncompression gives injectivity of restriction. The generic octonion rank and codimension-two restriction give generic rank at least three and a codimension-two base locus. |
| 130 | Proved | A compressing member has rank at most six, so (F3) suffices with (F1). The scalar-line case needs no specialization assumption. All 16 prior certified samples had rank eight, as recorded in the pinned logs. |
| 131 | Proved | Finiteness of the pulled-back geometric rank-six locus is equivalent to a nonzero discriminant. Use the real spectral theorem for the reverse implication. Noninjective octonion projections are permitted. One good modular direction suffices. |
| 132 | Exact finite data and bounded replays | All 121 distinct rational pencils in the full-gradient part of the frozen exception list have exact spectral and commutant certificates. Both negative drivers and all six archived sample runs reproduce their logs with strict guards. |
| 133 | Statements only | Eleven Lean declarations typechecked, including normalized sign classification, count, real and geometric formulations of the discriminant criterion. Kernel replay covers definitions only. |
| 134 | Refuted conjecture | Realification gives a real irreducible pair of commutant dimension two. The moving-kernel example has scalar commutant and full generated algebra. Both pencils have identically zero discriminant. |

[Items 127–130, complete proof review](proofs/reduction.md) · [Item 131, spectral proof and qualifications](proofs/spectrum.md) · [Item 132, exact arithmetic](pencils/README.md) · [Item 133, Lean scope](lean/README.md) · [Item 134, fixed counterexamples](examples/README.md)

### Corrections to carry forward

* In Step 7 let $e$ be the octonion unit component of $P$. On a nonscalar line, $\phi(H)=\mu ss^t$ for some member with $\mu\ne0$. Then $e^t\psi(H)e=-\mu$, so $e\notin U_0$. Only in the scalar case does $e$ belong to the restricted radical. The two surjections out of $W$ avoid this problem. A rank bound for generic restricted quadrics does not require the bound at every prescribed basis member.
* The post-proof remark about a curve in $R^u_6$ needs the **sum** of its two generic ranks to be at most eight. The quaternion cutoff of two is equivalent to this condition at generic octonion rank six. Lower octonion ranks allow a larger cutoff. The optional full indefinite pencil comparison concerns geometric multiplicities.
* Three unsuccessful modular probes provide no proof of degeneracy. A positive simple-spectrum test must have a nonzero constant gcd. The projected-minor tests also require independent endpoints and a valid point at infinity. [The replay wrapper](certificates/replay.py) applies these guards in temporary copies, including the earlier zero-polynomial fix. It retains the original files verbatim and uses explicit negative controls. The references to “Lemma 34.3” in script comments mean **Lemma 34.4**.
* The common commutant consists of solutions of a linear system. Its modular dimension bounds the rational dimension from above. Exact integral solutions and matching rank bounds certify equality here. Real orthogonal reducibility requires a nonscalar **symmetric** commuting matrix. Example R illustrates why dimension alone does not suffice. The skew dimension counts independent operators.
* The order-12 figure 384/400 from the previous audit pooled two tests. Its strict count was 265/400. The new seeded driver has a different sequence of frames. Its 400/400 result is a separate sample and does not measure a paired gain of 16 frames.

## Reconciled evidence

| Frozen order-12 identity rows | Count | Consequence for Theorem 34.1 |
|---|---:|---|
| Gradient rank below three | 124,312 | (F1) fails |
| Compressed, $\Delta\not\equiv0$ | 2,032 | (NC) fails |
| Compressed, $\Delta\equiv0$ | 424 | (NC) and (F3w) fail |
| Uncompressed, $\Delta\equiv0$ | 16 | (F3w) fails |
| **Total** | **126,784** | **No false positive** |

We inherited the earlier gradient and compression classification and joined its [608 indexed triples](inputs/previous/index.txt) back to the fixed exception list. The 2,472 full-gradient rows give 242 ordered octonion pairs and 121 distinct spans. The 440 degenerate rows reduce to **23 pencils**. For each, all 57 exact directions $[1:t]$, $-28\le t\le28$, have repeated roots. A nonzero degree-56 binary discriminant cannot have 57 projective zeros. All other 98 representatives have simple spectrum at $[1:-28]$. An independent standard-library verifier checks the discriminants with integer trace Gram determinants and verifies all commutant bases.

Every degenerate row has a common symmetric commutant dimension of at least two. All 23 degenerate pencils have the repeated eigenvalue $8(b+c)$. For 10 pencils its generic two-dimensional eigenspace is fixed. For 12 it has a one-dimensional fixed part, and for one its generic dimension is four with a two-dimensional fixed part. The last pencil covers the 16 uncompressed rows and has an explicit commuting orthogonal complex structure. These descriptions are exact for this finite input. They do not exhaust possible degeneracy mechanisms.

### Archived sample replays

The six rows below are the fixed scan34.py runs, replayed with the original seeds and sizes only. Each counted frame passed both finite-locus certificates, noncompression and the direct root test. A direct success means at least one of ten probes passed. The last two runs processed only frames failing (F2).

| Seed | Order | Labelings × frames | Selected successes | Among them (F2) fails |
|---:|---:|---:|---:|---:|
| 1 | 12 | 100 × 4 | 400 | 15 |
| 2 | 20 | 100 × 4 | 400 | 6 |
| 5 | 28 | 40 × 4 | 160 | 2 |
| 6 | 44 | 12 × 3 | 36 | 0 |
| 3 | 12 | 400 × 12 | 197 | 197 |
| 4 | 20 | 300 × 12 | 92 | 92 |

The line test and simple-spectrum results agreed on these recorded runs. Agreement is not a general property of two bounded certificate routines. The relative frequencies are experimental. The two independent §9 counterexamples apply to general real symmetric pairs, with no assertion of a Hadamard realization. Universal aligned-frame existence and the two generic-route existence obligations at higher orders remain open in this audit.

## Reproduction and custody

Run in this directory from a clean extraction. The integrity check rejects extra files. The recorded runtime was CPython 3.13.2 with [these Python packages](requirements.txt). Each mode includes the preceding checks. No run requires network access.

~~~sh
bash replay.sh --stdlib
bash replay.sh --exact
bash replay.sh --full
~~~

* **stdlib** checks file identities, the trace Gram determinants, the 121 exact commutant bases and the weighted records using only standard Python, Bash and diff.
* **exact** also rebuilds the matrices, row assignment, discriminant gcds, symbolic repeated factors and exact rational nullspaces. It checks the two fixed counterexamples, their original driver and the modular negative controls.
* **full** adds negctl34, commutant with the first 400 positive controls and the six fixed scans. The wrapper compares original stdout byte for byte and checks the auxiliary audit logs. The old hard-coded source paths are never needed outside the copied inputs.
* For the separate offline Lean typecheck set MATHLIB_DIR and, if needed, MATHLIB_DEPS as in [lean/README.md](lean/README.md). No proof of the propositions is claimed.

The [input manifest](inputs/SHA256SUMS) covers 26 files matched to the pinned Git blobs and upstream SHA-256 list, plus two immutable inputs matched to the accepted prior commit. The [archive manifest](SHA256SUMS) covers the whole audit except itself. [Per-row mapping](pencils/rows.tsv) · [Matrices and exact tests](pencils/pencils.jsonl) · [Integral commutant bases](pencils/kernels.jsonl) · [Counterexample matrices](examples/examples.json).

Only the new private audit directory is added. No completed order-12 census or note 33 audit was repeated. No higher-order census, new seed sweep, publication or paid API generation was undertaken.
