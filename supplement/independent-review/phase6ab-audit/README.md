# Independent audit of note 33 · Items 121–126

**Private verification record.** Theorems 33.2 and 33.3 pass. Proposition 33.4 passes with the coefficientwise interpretation of its geometric rank condition. The conclusion of Corollary 33.5 also passes, but the rank-seven containment in the submitted proof is false. The repair below uses only its stated hypotheses. The upstream line tests need a zero-polynomial guard. All positive exits traced in this audit passed the extra guard.

| Item | Finding | Evidence |
|---|---|---|
| 121 | Proved. Root classes live in projective dimension seven. The test is pivot-independent, and the two child tests descend to a six-dimensional vector quotient. Use polar rows consistently and impose the open conditions successively. | [Root proof](proofs/root.md) |
| 122 | Proved. At a rational frame with independent gradients and geometrically finite $X_8$, a regular full flag exists exactly when no member compresses the tangent. The incidence has dimension at most six. The isotropic bound covers failure of the child independence test. | [Theorem 33.2](proofs/root.md) |
| 123 | Proved as a sufficient criterion in the mixed family. The invertible norm form makes $X_8$ proper. At a generic rank-seven or rank-eight bad point of the specified type, $N_v\subseteq\Lambda_K$, forcing equality when the latter has dimension two. Use the varying base-locus incidence over each geometric curve. | [Theorem 33.3](proofs/root.md) |
| 124 | Exact characteristic-zero calculation and separate modular replay. Every one of the 126,784 frozen exceptions is obstructed at the identity. The line-certificate mathematics passes. Two implementations can wrongly accept an identically zero gcd. | [Exact proof](obstructions/README.md) · [Modular audit](certificates/README.md) |
| 125 | Proposition proved when every nonzero coefficient tuple has octonion rank at least seven, as certified in code. Corollary proved after correcting its argument. The reported block count pools two different tests. | [Block proofs](proofs/blocks.md) · [Scalar witnesses](certificates/isolated.log) · [Block replay](certificates/block.log) |
| 126 | Proved component by component. The successful locus projects openly and geometric nonemptiness gives a rational frame and rational root. A witness for one component settles that component. | [Openness and density](proofs/root.md) · [Sample log checks](review/logs.log) |

## Corrections for the source author

1. **Corollary 33.5.** On $L_0$, the quaternion summand of the kernel forces $\langle K\rangle\subseteq\Lambda_K\subseteq L_0$. At rank seven the extra kernel direction can cut $\Lambda_K$ to a line. Three archived examples satisfying every hypothesis do this at all eight geometric singular points of their respective pencils. The resulting line is precisely condition (b). If instead $\Lambda_K=L_0$, the two irreducible independent base quadrics give codimension two. Those alternatives already prove the corollary. In fact the generic ranks are eight for $K$ and nine for the augmentation. A constant-rank-seven symmetric binary pencil of size eight would have a nowhere-zero rank-one adjugate of odd degree, which is impossible. Use this proof or a rank-eight witness. Two separate specialization bounds do not justify the inference about their difference.
2. **Proposition 33.4 and its data.** Require the octonion projection to be injective as part of (F3). A plane of quaternion forms containing the identity has at most two rank-one points. The pooled order-12 sample of 384/400 successes consists of 265 strict passes and 119 passes via finite octonion low-rank locus plus noncompression. All 119 fail strict (F3) in characteristic zero. The strict criterion covers 97 of the 100 sampled labelings and the pooled criterion covers 100.
3. **Software.** In both line routines, accept a trimmed gcd of length exactly one. In cert2 also change the early exit. Check the point at infinity and independence of the endpoints. See the [reproducible false positives](certificates/lines.py). The source snapshot is unmodified.
4. **Conventions.** For $K_x=B_K(x,-)$, use $K_x(x)=K(x)$. The derivative has the factor two. The vanishing tests are unaffected. Treat individual failure predicates on their appropriate domains. Overall success is open. A failed sufficient criterion does not classify a frame as unsuccessful.

## Independent order-12 result

| Identity obstruction | Distinct full-gradient triples | Frozen rows |
|---|---:|---:|
| Gradient rank one or two | — | 144 + 124,168 |
| Compression, finite $X_8$ | 412 | 904 |
| Compression, a line in $X_8$ | 194 | 1,552 |
| No compression, finite $X_8$ | 0 | 0 |
| No compression, pencil of rank at most four | 2 | 16 |
| **Total** | **608** | **126,784** |

The [index](obstructions/index.txt) groups only identical ordered triples. Its multiplicities come from all the frozen rows. The two [independent line projections](certificates/lines.log) and the [original driver](certificates/negative.log) agree with the characteristic-zero analysis. The 16 cases in the last class require the separate isotropic argument, since containing a low-rank curve alone does not preclude success. The no-success statements concern the full regular flag at this frame, not every rational deformation strategy or every conjugator of the labeling.

## Experimental evidence and limits

[Log arithmetic](review/logs.py) reconciles the archived totals. Only the three pinned order-12 drivers named below were replayed. The order-20 first-frame result counts 80,000 successes across two bases and two determinant signs. The 160,000 hardness trials use the identity and 99 signed permutations per labeling. The 1,243 dependent-block trials come from a separate sampled run. The ten C1 misses across the order-20 through order-44 exp2 files correspond to ten logged direct passes, each at 30 of 30 roots. The order-12 control's three deficient first frames occur in two labeling records. The scalar and dependent-block drivers change random consumption, so do not identify their samples by seed alone. The order-20 figure 386/400 is a pooled figure as well. Its summary alone does not identify the strict intersection count.

These are frequencies in selected data. A positive modular witness under the stated conditions proves a fact about the corresponding instance. A recorded aggregate alone does not reproduce those individual certificates. No full order-12 census was repeated and no higher-order census or frame search was performed. The earlier two-component coverage of order 12 is inherited. Universal existence in each component for every regular higher-order labeling remains open here. This is a written proof and exact-computation audit, without a claim of Lean verification.

## Reproduction

Run from the directory containing this file. The recorded environment was CPython 3.13.2 with [pinned Python packages](requirements.txt). The checks use local files, Python, Bash and diff. Neither mode requires GitHub, a user home layout, or any API calls.

~~~sh
python3 -I -B verify.py
bash replay.sh --quick
bash replay.sh --full
~~~

Quick mode verifies the inventory, recomputes the exact classification and index, checks the independent modular projections and negative controls, verifies the five exact scalar examples, and checks the recorded sample arithmetic. Full mode includes quick mode and adds the guarded upstream negative, block and scalar replays at order 12. Each of these three was executed and matched its original log byte for byte. The commands compare outputs with the committed logs and fail on any difference. Reproduce in a clean extraction because the integrity check rejects extra files. Use the wrapper for the upstream scripts, whose original path constants are relocated only in temporary copies. The exception file is already included.

## Provenance

* Pinned research source (private research repository, commit `5362d53`, `hadamard-euler-targetC-priorities`) · [note 33](inputs/notes/33_root_reduction_and_frame_classification.md) · [handoff](inputs/handoff/codex_audit_phase6ab.md).
* Frozen audit (private research repository, commit `88472ba`, `phase6aa-audit`) furnished only previously established results and the [exception list](inputs/previous/exceptions.txt.xz). Its representative and five involutions match the pinned A28 inputs byte for byte.
* All 55 imported note 33 files were matched against the source Git blobs and its SHA-256 manifest. The exception list was matched against its earlier Git blob. See the [56 input hashes](inputs/SHA256SUMS) and [audit manifest](SHA256SUMS). This branch adds only the independent audit directory. No change to the source notes, prior verification branch or published editions is required.
