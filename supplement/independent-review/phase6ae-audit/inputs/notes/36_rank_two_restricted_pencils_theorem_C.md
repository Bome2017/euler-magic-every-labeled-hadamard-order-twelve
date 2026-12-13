# 36. Rank-two restricted pencils: Theorem C, the dichotomy and the rank-4 trap (phase 6ae, 2026-12-13)

Assignment (San, 17:38Z, continuing from ea024fa): accept Codex's note 34 audit at 85cd6a0; work on Option 2 (refining
Theorem B) before universal finiteness of B; recover the noncompressed hunt2B frame that failed all ten roots and settle
its exact restricted net, joint locus B and generic root verdict; verify the proposed Theorem C and the rank-at-most-two
dichotomy; build a guarded certificate with restricted 3 × 3 minors; test it on the 16 noncompressed identity
obstructions, the uncertified nearby frames and the failed frame; then classify low-rank restricted pencils and frame
escape, with no broad sampling. The objective stays existence of a successful conjugator for each regular labeling in
each component, not that every frame meets a sufficient condition. Notes 27–35 and all published editions are unchanged.

Labels: proven, verified, experimental, conjecture, open. Notation of note 35: N = ⟨F0, FD, FA⟩, P = e0 + e4, N_P,
T = ann N_P (dim 9), U = T/⟨P⟩ (dim 8), K̄ the induced form on U, N_v, S, A_v = (S ∩ T)/⟨P⟩ (dim 6 under (1)–(2)).
New: **R2 = {[K] ∈ P(N) : rank K̄ ≤ 2}**. Aligned frames: K = K_q ⊕ K_u, K_q = φ(K) = (a − n(b+c))I4 + bW_D + cW_A.

## 1. Codex's note 34 audit (85cd6a0), accepted

Items 127–131 pass; 132 gives exact characteristic-zero data; 133 is statements only; 134 confirms both §9
counterexamples. Carried into this archive:
1. **Step 7 of Theorem 34.1** is repaired as Codex states: on a nonscalar line φ(H) = μ ssᵗ with μ ≠ 0, so eᵗψ(H)e = −μ
   and the octonion unit component e of P is *not* in the restricted radical U₀ (only in the scalar case is it). The
   argument goes through the two surjections out of W, and only a generic restricted rank bound is needed. The remark
   after the proof needs the *sum* of the two generic ranks of a curve in R⁶_u to be at most eight.
2. **Exact discrimination of the 121 distinct octonion pencils** of the full-gradient order-12 exception rows: 23
   pencils (440 rows) have identically zero discriminant (57 exact directions with a repeated root, more than the degree
   56 allows); the other 98 have simple spectrum at [1 : −28]. All 23 degenerate pencils have the repeated eigenvalue
   8(b + c); the one covering the 16 noncompressed rows has a generic four-dimensional eigenspace and a commuting
   orthogonal complex structure. Codex does not claim these mechanisms are exhaustive, and neither does this note.
3. Three failed modular probes prove no degeneracy; positive tests need a nonzero constant gcd, independent endpoints
   and a point-at-infinity check (already the rule since note 35). Script comments citing "Lemma 34.3" mean Lemma 34.4.
4. Real orthogonal reducibility of a symmetric pair needs a nonscalar *symmetric* commuting matrix; commutant dimension
   alone does not decide it (Example R).
5. The new seeded 400/400 at order 12 is a separate sample, not a paired gain over the strict 265/400.

## 2. The frame that failed all ten roots (recovered by type, verified exactly)

**What could not be recovered.** hunt2B kept only the first ten noncompressed examples and its seed is not recorded
in the log. Replays of the unchanged driver with seeds 0–23, 42, 99, 100, 123, 1213, 1234, 2026, 12345 and 20261213
(`hunt2C.py`, M = 12) do not reproduce the archived tally (92 gradient failures, 5,058 simple-spectrum frames), so that
exact frame is lost. This is stated rather than papered over.

**What was recovered.** `hunt2C.py` keeps every noncompressed frame. Across the 33 replay seeds (`seedsearch.txt`),
15 noncompressed frames have no success in ten roots. Every one is a block-preserving signed-permutation frame of one of
the 16 noncompressed identity obstructions (10 distinct labelings, all of signature class 2), and the exact
Proposition 36.5 witness proves generic failure at all 15 (`witness_all.log`). The lost frame came from the same seed
rows by the same driver, so it is very likely one of these (not proven). The four from seeds 3, 6, 7, 42 (rows 78788,
72815, 84304, 84304) were analysed in full over Q (`exq.py`, `ana.py`, `line.py`, `witness.py`):
* the restricted net is noncompressed, of generic rank 8;
* the gcd of projected 3 × 3 restricted minors in Q[a, b, c] is a − 8b − 8c, and that of 5 × 5 minors is (a − 8b − 8c)³;
* on the line L = {a = 8(b + c)}: rank over Q(t) of K̄ is 2 and of K is 4; K_q ≡ 0 (the quaternion blocks of DmᵀDm and
  AmᵀAm both equal 4I, so FD, FA have quaternion block −8I), and K_u has rank 4;
* hence L ⊆ R2 ⊆ B: **B is genuinely positive-dimensional**, not just uncertified;
* generic root verdict: **no root succeeds** (Proposition 36.4 below, with an exact witness).

## 3. The dichotomy for R2 (proven)

**Lemma 36.1.** Assume rank F̄0 ≥ 6 (true under (F1), note 35 §2). Then R2 is either finite or a whole projective line.

*Proof.* R2 is closed in P(N) ≅ P². If it contains three non-collinear points K̄1, K̄2, K̄3, they span N̄, so every member
has rank ≤ rank K̄1 + rank K̄2 + rank K̄3 ≤ 6; since rank F̄0 ≥ 6, each K̄i has rank exactly 2 and their 2-dimensional
image spaces in U* are independent. In dual coordinates adapted to these images, aK̄1 + bK̄2 + cK̄3 is block diagonal
with three nondegenerate 2 × 2 blocks, of rank 2·#{nonzero coefficients}; so the only members of rank ≤ 2 are the
three original points (rank one cannot occur). Otherwise R2 lies in a line; a closed infinite subset of a line is the
line. ∎

**Lemma 36.2.** R2 ⊆ B. *Proof.* T has codimension 3, so rank K ≤ rank(K|T) + 2·3 = rank K̄ + 6 ≤ 8. ∎

## 4. Theorem C (proven)

**Theorem 36.3 (Theorem C).** If (F1) holds, the frame is not compressed and R2 is finite, successful rational roots
exist. By Lemma 36.1, the hypothesis "R2 finite" fails only when the restricted net contains a whole pencil of forms of
rank at most two. By Lemma 36.2 Theorem C contains Theorem B, and hence Theorem 33.2's sufficient direction.

*Proof.* By Theorem A the set Ω₁ ⊂ P(U) where (1)–(2) hold (with nonzero pivot value) is dense open, and its complement
Z₁ is a proper Zariski-closed set. Let v be a **real** root in Ω₁ at which (3) fails.

*(a) A real obstructing member.* The pivot G, H1 = M1 − (M1(v)/G(v))G, H2 and S = ker T1 are all defined over R. The map
(α, β) ↦ αH1|S + βH2|S is a real linear map whose kernel is nonzero over C; so it has a nonzero real kernel vector, and
K = αH1 + βH2 is a nonzero real member of N_v vanishing on S. As in Theorem B, K(v) = 0, rank K ≤ 8, and K̄ vanishes
on the 6-dimensional A_v, so r = rank K̄ ≤ 4; K̄ ≠ 0 by noncompression.

*(b-i) r ≤ 2.* [K] ∈ R2(R), a finite set, and v̄ lies on the proper real quadric Z(K̄).

*(b-ii) r ∈ {3, 4}.* Over C a totally isotropic subspace of a rank-r form on an 8-space has dimension at most
(8 − r) + ⌊r/2⌋ = 6, and a maximal one contains the radical D = ker K̄ (W + D is isotropic). A_v ⊗ C is isotropic of
dimension 6, hence maximal, so D ⊆ A_v; both are real, and dim D = 8 − r ≥ 4.
*Signature.* F0_P ∈ N_P, so T ⊆ P^⊥ (F0-orthogonal) and U = T/⟨P⟩ embeds isometrically (for F̄0) in P^⊥/⟨P⟩, which is
nondegenerate of signature (3, 7). Real totally isotropic subspaces there have dimension ≤ 3, so F̄0|D ≢ 0 and some real
d ∈ D has F̄0(d) ≠ 0. (Over C this fails: a 4-dimensional F̄0-isotropic subspace can exist, which is why (a) matters.)
*The cubic.* K and F0 are independent (rank F̄0 ≥ 6 > 4); complete them by some L ∈ {F0, FD, FA}. M = F0(v)L − L(v)F0
lies in N_v = span(H1, H2), and every member of N_v has its polar row at v vanishing on S ∩ T (rows H1_v, H2_v of T1).
So B_M̄(v̄, d) = 0, i.e. C_d(v̄) = F̄0(v̄)B_L̄(v̄, d) − L̄(v̄)B_F̄0(v̄, d) = 0, besides K̄(v̄) = 0.
*C_d does not vanish on Z(K̄).* Z(K̄) is an irreducible quadric of dimension 6 (r ≥ 3), stable under v ↦ v + td for
d ∈ ker K̄, and F̄0 ≢ 0 on it (else F̄0 ∈ (K̄), impossible by rank). If C_d ≡ 0 on Z(K̄), then the derivative in t of
ρ(t) = L̄(v + td)/F̄0(v + td), which is C_d(v + td)·2/F̄0(v + td)², vanishes on each such line, so ρ is constant; comparing
t² coefficients (F̄0(d) ≠ 0) gives L̄ = λF̄0 on Z(K̄) with λ = L̄(d)/F̄0(d), first where F̄0 ≠ 0 and then everywhere by
density. A quadric vanishing on the irreducible reduced quadric Z(K̄) is a multiple of K̄: L̄ − λF̄0 = μK̄, a nontrivial
dependence among L̄, F̄0, K̄, contradicting noncompression. So the fibre Ob_K = Z(K̄) ∩ Z(C_d) has complex dimension ≤ 5,
and real dimension ≤ 5.
*Count.* {rank K̄ ≤ 4} is a proper closed subset of P(N) (it misses [F0]), so its real points have dimension ≤ 1. The
real semialgebraic incidence I = {([K], [v̄]) : rank K̄ ∈ {3,4}, K̄(v̄) = 0, B_M̄(v̄, d) = 0 for all M ∈ N_v, d ∈ ker K̄}
has fibres inside Ob_K, so dim I ≤ 1 + 5 = 6, and so has its projection to P(U)(R).

*(b) Zariski properness and rational density.* Let Bad ⊂ P(U) be the set of roots where Criterion 32.3 fails. Success
is open (Proposition 33.6 and item 121), so Bad is Zariski closed, defined over Q at a rational frame. By (a), (b-i) and
(b-ii), Bad(R) ⊆ Z₁(R) ∪ ⋃_{[K] ∈ R2(R)} Z(K̄)(R) ∪ π(I), each of real dimension ≤ 6. If Bad were all of P(U) its real
points would be P⁷(R), of dimension 7. So Bad is a proper Zariski-closed subset defined over Q; P⁷(Q) is Zariski dense,
so a rational v̄ ∉ Bad exists, and it lifts to a successful rational root (item 126). ∎

**Corollary 36.4.** Under (F1) and noncompression, if every root fails then R2 is a projective line of forms of
restricted rank ≤ 2. (Lemma 36.1 and Theorem C.) "R2 finite" is open in the frame (as for B in note 35 §3), so the
generic route needs, per component, a frame with (E1) independent gradients, (E2) noncompression and (E3″) R2 finite,
each witnessed separately (Proposition 33.6). (E3″) is weaker than (E3′) B finite.

## 5. The rank-4 trap (proven) and what the low-rank pencils look like

**Proposition 36.5.** At an aligned frame, suppose the restricted net contains a line L on which K_q ≡ 0, and K_u has
generic rank 4 on L. If at one root v the member K ∈ L ∩ N_v has rank K_u = 4 and K_u e4, K_u v_u independent, then no
root succeeds.

*Proof.* L and N_v are lines in P(N), so they meet: some nonzero K ∈ L ∩ N_v ⊆ span(H1, H2) at any root with nonzero
pivot. K = 0 ⊕ K_u, so the rows K_P = (0, K_u e4) and K_v = (0, K_u v_u) are in the span of the rows of T1, and S lies
in their kernels. Let W = ker K_u and V = R⁸/W with the nondegenerate form Q induced by K_u (dim 4). The images ē4, v̄_u
are Q-isotropic and Q-orthogonal: K_u(e4) = K(P) = 0, K_u(v_u) = K(v) = 0, K_u(e4, v_u) = K_P(v) = 0 (v ∈ T). If they are
independent, I = ⟨ē4, v̄_u⟩ is a 2-dimensional totally isotropic subspace of a 4-dimensional nondegenerate space, so
I^⊥ = I. The image of π_u(S) in V lies in I^⊥ = I, so K_u vanishes on π_u(S) and K vanishes on S: (3) fails. The two
conditions are open in v; the witness makes them hold on a dense open set of roots, so failure holds there, and since
failure is closed, everywhere. ∎

This is Codex's isotropic argument for the 16 noncompressed identity rows (item 124), now stated for any aligned frame.
`witness.py` checks the witness exactly over Q at all 15 recovered failing frames: K(v) = 0,
K_q = 0, rank K_u = 4, rank[K_u e4, K_u v_u] = 2, isotropy values 0, v ∈ T. **Verified.**

**What the low-rank pencils look like (exact per frame; experimental as a pattern).** Every frame examined with R2
not certified finite has R2 equal to the same line {a = 8(b + c)} = ker φ, with K_q ≡ 0 on it, and both quaternion
Gram blocks equal to 4I:
| frames | R2 (exact gcd of 3 × 3 minors) | rank K on L | rank K̄ on L | roots |
|---|---|---|---|---|
| 16 identity obstructions (`ident16.py`) | a − 8b − 8c | 4 | 2 | all fail (Prop. 36.5, Codex 124) |
| recovered failures (all 15; full analysis at 4) | a − 8b − 8c | 4 | 2 | all fail (Prop. 36.5, witness) |
| replay seed 3, R2 a line, succeeding | a − 8b − 8c | 6 (12 frames), 5 (1 frame) | 2 | 10/10 succeed |
So far: R2 a line ⇒ L = ker φ, and the frame fails iff rank K = 4 on L. **Open:** (i) prove that a rank-≤2
restricted line at an aligned frame must be ker φ (equivalently forces scalar quaternion blocks); (ii) prove success
when rank K ≥ 5 on that line (Theorem C does not apply there, and Proposition 36.5's isotropy needs rank 4).

**Frame escape (experimental, a targeted test).** `escape.py`: each of the 16 trap labelings at 12 random
block-preserving and 12 random general signed-permutation frames (384 frames): every frame has independent gradients,
no compression, R2 certified finite, and a simple-spectrum octonion member; Theorem C and Theorem 34.1 both apply, and
all 384 succeed directly. The trap is a property of special frames (those keeping scalar quaternion blocks with a rank-4
eigenspace), not of the labelings.

## 6. Data for the certificate (verified per frame; experimental as frequencies)

Guarded modular test `thmC.R2fin`: independent endpoints, projected 3 × 3 determinants of the restricted 9 × 9 matrix
on the line (degree ≤ 3, four points), zero polynomials skipped, gcd of the nonzero ones a nonzero constant, and rank of
the restricted endpoint at infinity > 2. Exact counterpart: gcd in Q[a, b, c] of projected 3 × 3 minors equal to a
constant (`ana.py`); a constant gcd proves R2 finite.
* **Identity exceptions** (`testC.py ident`, all 126,784 rows): 124,312 fail (F1), 2,456 compressed (Theorem C never
  applies), 16 noncompressed with R2 not finite, no success at 3 roots. No false positive.
* **Codex's five scalar fixtures:** R2 finite, Theorem C applies, 20/20 roots succeed.
* **Replay seed 3** (`testC.py replay`, the 107 noncompressed frames without a simple-spectrum member): 71 with B
  certified finite also have R2 finite; of the 36 with B not certified, Theorem C certifies 22 (all succeed); 14 have R2
  a line (13 succeed, 1 fails). Exactly (`exact22.py`): all 36 have the restricted rank-≤4 locus containing the line
  a = 8(b + c) (so Theorem B's failure there is genuine for the restricted condition), the 22 have constant 3 × 3 gcd
  (R2 finite over Q, agreeing with the modular test), the 14 have gcd a − 8b − 8c. No contradiction anywhere.

## 7. Status

* Proven: Lemma 36.1 (dichotomy), Lemma 36.2 (R2 ⊆ B), Theorem C with the real-member and Zariski-properness steps,
  Corollary 36.4, Proposition 36.5.
* Verified: the exact characterization of all four recovered failures and the 16 identity obstructions; the exact
  witnesses; the guarded certificate and its negative control.
* Experimental: the classification pattern in §5 and frame escape of the 16 trap labelings.
* Open: universal (E2) and (E3″) at n = 8k + 4 ≥ 20; §5 (i) and (ii); the lost hunt2B frame itself (only its type is
  recovered).

## 8. Scripts and logs

`scripts/A35`: `hunt2C.py` (replay of hunt2B keeping every noncompressed frame), `exq.py` (exact forms, tangent space,
restricted net, gcds, rank over Q(t)), `ana.py`, `line.py`, `witness.py`, `thmC.py`, `testC.py`, `lines14.py`,
`ident16.py`, `exact22.py`, `escape.py`, `witness_all.py`. `logs/A35`: `hunt2C/seed*.log` (33 replays) and `seedsearch.txt`, `witness_all.log`, `negC.log`,
`scalarC.log`, `replayC3.log`, `lines14_s3.log`, `ident16.log`, `exact22_s3.log`, `witness.log`, `escape.log`.
