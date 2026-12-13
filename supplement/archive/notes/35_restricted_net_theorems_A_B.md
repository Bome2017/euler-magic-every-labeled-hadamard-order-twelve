# 35. The restricted net on T/⟨P⟩: Theorems A and B, and Codex's note 33 audit (phase 6ad, 2026-12-13)

Assignment (San, 17:09Z, continuing from 807047d): accept Codex's note 33 audit at ccf8fc9 and incorporate the
corrected proof of Corollary 33.5, the identically-zero gcd safeguards and the distinction between strict and weakened
block-criterion successes; prioritize Option 2; verify proposed Theorems A and B and cross-reference the incidence work;
build an exact joint-locus certificate; test first on archived identity obstructions, scalar quaternion frames and
frames with positive-dimensional low-rank loci; decide whether the new criterion certifies frames Theorem 34.1 cannot.
Simple spectrum and octonion degeneracy stay secondary; the three known mechanisms of persistent multiplicity are not
claimed to be exhaustive. Notes 27–34 and all published editions are unchanged.

Labels as before: proven, verified, experimental, conjecture, open. Notation of notes 32–34: N = ⟨F0, FD, FA⟩,
P = e0 + e4, N_P the gradient rows, T = ann(N_P) (dim 9 under (F1)), N_v = {K ∈ N : K(v) = 0}. New:
U = T/⟨P⟩ (dim 8), K̄ the form induced by K on U (well defined: P is in the radical of K|T because K(P) = 0 and
K_P · T = 0), N̄ = {K̄}. Gradient rows are K_x = B_K(x, ·), so K_x(x) = K(x) (Codex's convention).

## 1. Codex's note 33 audit (ccf8fc9), incorporated

Accepted as recorded in phase6ab-audit/README.md. Items 121, 122, 123, 126 pass; 124 passes with a software defect;
125 passes with a corrected argument. What changes in this archive:

1. **Corollary 33.5.** The inclusion L₀ ⊆ Λ_K is false at rank seven; Codex exhibits it failing at all eight geometric
   rank-seven points of three archived pencils (fixtures 1, 2, 4). The corrected proof is ⟨K⟩ ⊆ Λ_K ⊆ L₀, so either
   Λ_K = ⟨K⟩ (condition (b)) or Λ_K = L₀ (two irreducible non-proportional quadrics, codimension 2). This is the
   argument of Corollary 34.3, which stands. Codex adds: generic rank on L₀ is 8 (a constant-rank-seven symmetric 8 × 8
   binary pencil would have a rank-one adjugate of odd degree with no zero, impossible), and generic augmented rank is 9.
   Fixtures 0 and 3 genuinely fail strict (F3) (rank-six members X + 8I and Y − 4√2 I).
2. **Zero-gcd safeguard.** cert2.x8_on_line_empty and blockcrit.unet_rank_le6_finite accept a trimmed gcd of length
   *at most* one, so an all-zero family of projected determinants can certify; cert2 also exits early on the first zero
   projection. Codex traced every positive exit in the replayed order-12 runs (904 + 125) and all were valid, but other
   unguarded positives are not validated. From this phase on every line test (`scripts/A34/thmB.py`: `strict_gcd`,
   `Bfin`, `X8fin`) requires independent endpoints, a trimmed gcd of length exactly one over the nonzero projections
   only, and a separate check at infinity. Note 34's Theorem 34.1 applications rest on the simple-spectrum certificate,
   whose gcd(f, f′) never involves a zero polynomial (f monic of degree 8, f′ with leading coefficient 8 ≠ 0 mod p); its
   r6fin column used the unguarded routine and is corroborating only.
3. **Strict versus weakened block criterion.** Proposition 33.4 read strictly ((F3): rank(−aI + bZ_D + cZ_A) ≥ 7 for
   every [a:b:c], which includes injectivity of the octonion projection) certifies 265 of the 400 order-12 frames and
   97 of 100 labelings; the weakened branch (finite octonion low-rank locus plus a separate noncompression check)
   certifies 119 more. Note 33 and the phase 6ab README reported the pooled 384/400 and 100/100. All 119 weak-only
   frames genuinely fail strict (F3) (a repeated eigenvalue in Z_D or Z_A, by Codex's rational gcd). The order-20 figure
   386/400 is also pooled. The weakened branch is exactly Theorem 34.1's hypotheses (with F2 now unnecessary).
4. **Conventions.** Failed sufficient criteria do not classify a frame as unsuccessful; success is open.

## 2. Theorem A (proven): conditions (1)–(2) are exactly noncompression

**Lemma 35.1 (the link).** Assume (F1). For v ∈ T outside the base locus of N̄ (so N_v has dimension 2 and a pivot
exists), conditions (1) and (2) of Criterion 32.3 hold at [v] if and only if v̄ lies in the kernel of no nonzero K̄,
K ∈ N.

*Proof.* (1) says the four rows H1_P, H2_P, H1_v, H2_v are independent; (2) says G_P is not in their span
(G_P|S = 0 iff G_P ∈ rowspace T1, since S = ker T1). Together they say the five rows G_P, H1_P, H2_P, H1_v, H2_v are
independent. G_P, H1_P, H2_P span N_P (dimension 3 by (F1)), so (1)∧(2) fails iff some nonzero K = αH1 + βH2 ∈ N_v
has K_v ∈ N_P. The annihilator of T in the dual is exactly N_P (T = ann N_P, both of complementary dimension), so
K_v ∈ N_P iff K_v|T = 0. Since K_v(P) = K_P(v) = 0, this is K̄_v̄ = 0 on U, i.e. v̄ ∈ ker K̄. Conversely v̄ ∈ ker K̄
gives K(v) = K̄_v̄(v̄) = 0, so K ∈ N_v, and K_v ∈ N_P. Pivot independence is item 121. ∎

This is the step the coordinator asked to see proved; it also gives the converse San did not state: under compression
some K̄ = 0, every v̄ lies in its kernel, and (1)∧(2) fails at every root (Codex's argument for the compressed
exceptions in item 124 is the special case).

**Theorem A.** Assume (F1). Conditions (1) and (2) hold on a dense open subset of P(U) if and only if the frame is not
compressed.

*Proof.* (⇐) Noncompression makes K ↦ K̄ injective, so N̄ is three-dimensional and no K̄ is zero. Also rank F̄0 ≥ 6:
F0 is nondegenerate on R¹², so the radical of F0|T is T ∩ T^⊥, of dimension ≤ 3, and quotienting by the radical
vector P does not change rank. Stratify P(N) by r = rank K̄ and let
 I = {([K], [v̄]) : v̄ ∈ ker K̄} ⊂ P(N) × P(U), with fibre P(ker K̄) ≅ P^{7−r} over the stratum of rank r.
* r = 0: empty (noncompression).
* r = 1: finite. If infinite, the rank-one locus (closed) contains an irreducible curve. A line of P(N̄) cannot consist
  of rank-≤1 forms: two independent rank-one forms ℓ₁², ℓ₂² (ℓ₁, ℓ₂ independent) give aℓ₁² + bℓ₂² of rank 2 for ab ≠ 0,
  so such a line has exactly two rank-one points (San's count). A non-line curve contains three non-collinear points,
  hence three rank-one forms spanning N̄, and then every member of N̄ has rank ≤ 3, contradicting rank F̄0 ≥ 6.
* r = 2: the rank-≤2 locus is closed and misses [F0], so it has dimension ≤ 1.
* r ≥ 3: the stratum has dimension ≤ 2.
Each stratum gives dim I ≤ 6 (0 + 6, 1 + 5, 2 + 4 at most), below dim P(U) = 7, so the projection of I to P(U) lies in
a proper closed set. Off it, and off the base locus of N̄ (proper, since some K̄ ≠ 0), Lemma 35.1 gives (1)∧(2).
(⇒) Shown after Lemma 35.1. ∎

Cross-reference. This is the incidence count of Theorem 33.2's proof (Codex item 122: incidence dimension ≤ 6) with the
finiteness of X8 removed: X8 is not needed for (1)–(2), only for (3). Note 32's Lemma 32.4 / Lemma 33.1 and the fibre
bound 11 − r in T concern the full forms K on T; Theorem A replaces them, for (1)–(2), by the restricted forms on U,
where the needed bound comes from rank F̄0 ≥ 6 alone.

## 3. Theorem B (proven): a joint low-rank locus controls condition (3)

Let **B = {[K] ∈ P(N) : rank K ≤ 8 and rank K̄ ≤ 4}**, a closed subset of P(N).

**Theorem B.** If (F1) holds, the frame is not compressed and B is finite, successful rational roots exist.

*Proof.* Take v̄ in the dense open set of Theorem A, so (1) and (2) hold. Then the five independent rows of Lemma 35.1
cut S ∩ T to dimension 7: every member of N_P vanishes on T, so S ∩ T = T ∩ ker H1_v ∩ ker H2_v, and H1_v, H2_v
stay independent on T because no nonzero combination lies in N_P = ann T (same lemma); so dim S ∩ T = 9 − 2 = 7. S ∩ T contains P
(H_i,v(P) = H_i,P(v) = 0) and v.
Suppose (3) fails: αH1|S + βH2|S = 0 for some (α, β) ≠ 0. Then K = αH1 + βH2 is a nonzero member of N_v, so K(v) = 0,
and K vanishes identically on S. S has dimension 8 in R¹², a totally isotropic subspace for K, so rank K ≤ 2·(12 − 8)
= 8. K also vanishes on S ∩ T, whose image (S ∩ T)/⟨P⟩ has dimension 6 in U, so rank K̄ ≤ 2·(8 − 6) = 4. Hence
[K] ∈ B and K̄(v̄) = 0.
**Dependence on noncompression, stated explicitly:** for every [K] ∈ B, K̄ ≠ 0 (otherwise K vanishes on T), so
Z(K̄) = {v̄ : K̄(v̄) = 0} is a proper quadric hypersurface of P(U). With B finite, the union of these finitely many
proper hypersurfaces with the exceptional set of Theorem A is a proper closed subset of P(U). Any v̄ outside it
satisfies (1), (2) and, by the contrapositive above, (3). P(U) is rational and defined over Q at a rational frame, so
rational points are dense, and a rational v with these properties is a successful rational root (Criterion 32.3,
items 121 and 126). ∎

**Relation to earlier criteria.**
* Theorem B strictly contains Theorem 33.2's sufficient direction: B ⊆ X8, so X8 finite implies B finite. It reaches
  frames where X8 has curves, provided every such curve has generic restricted rank ≥ 5.
* Theorem 33.3 and Theorem 34.1 allow curves in X8 of rank 7–8 under (b) or a base-locus condition; Theorem B instead
  allows any curve in X8 whose generic restricted rank is ≥ 5. The two are not comparable as statements. On a curve
  inside B with restricted rank 3–4, Theorem 33.3 may still apply and Theorem B does not.
* The 16 Codex exceptions with no compression (a line of generic rank 4 in X8) lie on the wrong side: the whole line
  is in B, and Codex's isotropic argument shows the frames fail. Theorem B cannot be weakened to "B contains no curve
  of rank ≥ 5" without a further argument; whether "the base-locus incidence over B has dimension ≤ 6" suffices, as in
  Theorem 33.3, is open.
* "B finite" is an open condition in the frame (B varies in a projective family over the frame variety, and the locus
  where its fibre has positive dimension is closed by upper semicontinuity). So, with Theorem A, the generic-conjugator
  route needs, in each irreducible component of the regular frame variety: (E1) independent gradients (note 31,
  Corollary 31.3), (E2) noncompression, (E3′) B finite, each at some frame of the component, combined by intersection
  (Proposition 33.6). (E3′) is weaker than the (E3) "X8 finite" of note 34 §6.

## 4. Exact certificate that B is finite (verified)

`thmB.Bfin`. Choose coefficient vectors c₁, c₂ ∈ F_p³, independent mod p (hence independent lifts), K(t) = K₁ + tK₂
and restricted K̄(t) = Tbᵀ K(t) Tb (Tb a 12 × 9 basis of T; P in the radical, so rank K̄ equals rank of this 9 × 9
matrix). For four random projections each, interpolate det(A₉ K(t) B₉) (degree ≤ 9, 10 points) and det(A₅ K̄(t) B₅)
(degree ≤ 5, 6 points). By Cauchy–Binet each is a combination of 9 × 9 minors of K(t), resp. 5 × 5 minors of K̄(t),
so every point of B on the line is a common root. Skip zero polynomials; require the gcd of the nonzero ones to be a
nonzero constant (`strict_gcd`, trimmed length exactly one); require K₂ ∉ B (rank K₂ > 8 or rank K̄₂ > 4). Lifting:
Codex rule 4 (projective reduction of geometric common zeros) and rule 2 (liftable tangent basis). Then B misses a line
over Q̄, so B is finite. Controls: an all-zero family is rejected, (0, 5) is accepted, (1 + t, 2 + 2t) is rejected
(common root −1).

## 5. Data (verified per frame; experimental as frequencies)

p = 1000003; targeted runs only.

* **Archived identity obstructions** (`negB.py`, all 126,784 rows): 124,312 fail (F1). Of the 2,472 with (F1),
  Theorem B applies to **none**. The 2,456 compressed rows fail (1)–(2) at every sampled root (3 per row) and the 16
  non-compressed rows satisfy (1)–(2) at every sampled root, exactly as Theorem A and Lemma 35.1 predict. B is not
  certified finite for the 16 (the generic-rank-4 line lies in B), as required. B is certified finite for 904 + 496
  compressed rows, so finiteness of B without noncompression is no evidence of success, as the proof says.
* **Codex's five scalar quaternion fixtures** (`scalarB.py`; X8 contains the line L₀ in all five): no compression,
  B certified finite, X8 **not** certified finite, Theorem B applies to all five, and all five succeed at 20/20 roots,
  including fixtures 0 and 3, which fail strict (F3). Theorem 34.1 also applies (finite octonion low-rank locus).
* **Random frames**: order 12, identity frame of 300 labelings: B applies at 300/300, Theorem 34.1 at 300/300, Theorem
  33.2 at 299/300 (one frame with X8 not certified finite), all succeed. Order 20, 60 labelings × 4 frames: all three
  apply at 240/240, all succeed. Frames with X8 not certified finite are rare: 1 of 3,600 at order 12 (B applies,
  succeeds), 0 of 1,200 at order 20.
* **Frames outside Theorem 34.1** (`hunt2B.py`): the 440 order-12 exception rows with (F1) and no simple-spectrum
  member, each moved to 12 nearby frames that keep the quaternion/octonion split. 130 frames kept an everywhere-degenerate
  octonion pencil (so Theorem 34.1's hypothesis fails):
  | not compressed, B finite, X8 finite (33.2 and B apply) | 57, all succeed |
  | not compressed, B finite, X8 not certified finite (**only B applies**) | 17, all succeed |
  | not compressed, B not certified finite | 38: 37 succeed, 1 no success at 10 roots (not classified) |
  | compressed | 18, none succeed |
  No contradiction: every frame where Theorem B (or 33.2) applies succeeds directly. **So Theorem B certifies frames
  that neither Theorem 34.1 nor Theorem 33.2 reaches** (17 here, all at order 12); Theorem 33.3 was not run on them.
  The first broader search (`huntB.py`: 634 exception labelings × 7 frames, any signed permutation) found no frame
  with an everywhere-degenerate octonion pencil at all, which is why the second search stays near the identity.

## 6. Status

* Proven: Lemma 35.1, Theorem A (an equivalence), Theorem B, the relation B ⊆ X8 (Theorem B ⊇ Theorem 33.2's sufficient
  direction), openness of (E3′).
* Verified: the guarded joint-locus certificate and its controls; the negative control over all 126,784 exceptions.
* Experimental: Theorem B applies at every sampled random frame at orders 12 and 20 and at 74 of 112 non-compressed
  frames with a degenerate octonion pencil; 17 of those are reached by no earlier criterion.
* Open: universal (E2) and (E3′) for every regular labeling at n = 8k + 4 ≥ 20; whether a dimension condition on the
  base-locus incidence over a curve in B can replace finiteness; the single unclassified frame in §5.

## 7. Scripts and logs

`scripts/A34`: `thmB.py` (Theorems A and B checks, guarded line tests), `negB.py` (expects Codex's decompressed
exception list), `scalarB.py` (reads Codex's `scalar_inputs.json`, copied to `scripts/A34/codex/`), `scanB.py`
(random frames; with a fifth argument, only frames with X8 not certified finite), `huntB.py`, `hunt2B.py`. `logs/A34`:
`negB.log`, `scalarB.log`, `idB12.log`, `mixB20.log`, `x8B12.log`, `x8B20.log`, `huntB.log`, `hunt2B.log`.
