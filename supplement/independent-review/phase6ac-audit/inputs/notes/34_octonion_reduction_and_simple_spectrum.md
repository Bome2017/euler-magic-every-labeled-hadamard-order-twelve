# 34. Removing the quaternion condition, the rank-seven fix, and the simple-spectrum criterion (phase 6ac, 2026-12-13)

Assignment (San, 07:46Z, continuing from 5362d53): Option 2 is primary; Codex audits note 33 in parallel. Verify
ChatGPT's strengthening of Proposition 33.4 that removes F2, including every exceptional case; revisit Corollary 33.5
in the rank-seven case; investigate a simple-spectrum sufficient condition and cross-reference notes 20–23; assess a
universal frame-selection theorem for the weaker octonion condition; keep generic continuous conjugators as the
primary alternative. Note 33 and every earlier note and manuscript are unchanged; corrections to 33.4/33.5 are stated
here, not edited in place.

Labels: **proven** (hand proof, checked here), **verified** (exact computation mod p with a stated lifting argument),
**experimental** (sampled frequencies), **conjecture**, **open**.

Setting and notation are those of note 33 §§2–4: order n = 8k + 4, 12 variables x = (x_q, x_u) ∈ R⁴ ⊕ R⁸, net
N = ⟨F0, FD, FA⟩, base point P = e0 + e4, T = ann(N_P), Λ_K = {K′ ∈ N : K′_P|ker K = 0}, X8 = {[K] : rank K ≤ 8}.
At a signed-permutation frame every member is block diagonal, K = K_q ⊕ K_u, with

  K_q = φ(K) = (a − n(b + c)) I₄ + b W_D + c W_A,  K_u = ψ(K) = −a I₈ + b Z_D + c Z_A  for K = aF0 + bFD + cFA.

W_D, W_A have constant diagonal 4 and Z_D, Z_A have constant diagonal n − 4. φ: N → Sym₄, ψ: N → Sym₈ are linear and
φ(F0) = I₄, ψ(F0) = −I₈. R6_u = {[K] ∈ P(N) : rank ψ(K) ≤ 6} (the "rank ≤ 6 locus of the octonion pencil" is taken
in P(N) through ψ, which need not be injective; see §3 for the plane).

## 1. Theorem 34.1: F2 is not needed (proven)

**Theorem 34.1.** At a signed-permutation frame suppose
 (F1) the three gradients at P are independent,
 (NC) the frame is not compressed (no nonzero K ∈ N vanishes on T), and
 (F3w) R6_u is finite.
Then every hypothesis of Theorem 33.3 holds, so successful rational roots exist.

**Corollary 34.2.** (F1) and (F3) suffice: (F3) (R6_u empty) implies (NC) and (F3w). Proposition 33.4 is the special case
with (F2) added; (F2) is redundant.

*Proof of 34.2 from 34.1.* A compressing K vanishes on the 9-dimensional T, so T is totally isotropic for K and
rank K ≤ 2·(12 − 9) = 6. Rank is additive over the blocks, so rank K_u ≤ 6, i.e. [K] ∈ R6_u. (F3) excludes this. ∎

*Proof of 34.1.* Isolated points of X8 need nothing beyond (F1), (NC) (Theorem 33.3 handles them through Theorem 33.2's
quadric argument). Let Γ be an irreducible curve in X8.

Step 1 (Γ has quaternion rank ≤ 1). R6_u is finite, so a generic point of Γ has corank K_u ≤ 1. Rank K ≤ 8 is corank
K ≥ 4, and corank is additive, so corank K_q ≥ 3, i.e. rank K_q ≤ 1, along Γ.

Step 2 (rank-one constant-diagonal blocks). φ(K) has constant diagonal. A symmetric rank-one 4 × 4 matrix is λuuᵀ; a
constant diagonal forces u_i² equal for all i, so u is a scaled sign vector s ∈ {±1}⁴. ±s give the same matrix, so
there are exactly 8 projective classes ssᵀ. Hence

  {rank φ(K) ≤ 1} = ⋃_s P(Λ_s), Λ_s = φ⁻¹(span ssᵀ) ⊇ ker φ,

a finite union of linear subspaces of P(N). None is all of P(N), because φ(F0) = I₄ has rank 4, so dim Λ_s ≤ 2.

Step 3 (one sign vector per curve; the coordinator's first point). The irreducible Γ lies in one P(Λ_s) with
dim Λ_s = 2, so Γ = L := P(Λ_s) is a projective line. φ(Λ_s) ⊆ span ssᵀ is at most one-dimensional, so a single line
cannot carry two sign classes: if ssᵀ and s′s′ᵀ (s′ ≠ ±s) both lay in φ(Λ_s) the image would be two-dimensional.
The only way two indices s, s′ give the same Λ is φ(Λ) = 0, i.e. Λ = ker φ (the scalar case, §2). So:
 (i) non-scalar case: φ(L) = span ssᵀ for one s, and the common quaternion kernel is Q0 = s⊥, dim Q0 = 3;
 (ii) scalar case: L = P(ker φ), φ|L = 0, Q0 = R⁴.
In both cases dim Q0 ≥ 3, and the point of L where φ vanishes (case (i), a single point) does not affect Q0, which is
the common kernel of all K_q, K ∈ L.

Step 4 (generic rank on L is 7 or 8). L is a line and R6_u is finite, so the generic member of L has rank K_u ≥ 7.
Also rank K_q ≤ 1 on L and L ⊆ X8, so rank K ∈ {7, 8} generically. (Case (i) with generic corank K_q = 3 needs
det K_u ≡ 0 on L for L to lie in X8 at all; if det K_u ≢ 0, generic rank is 9 and L is not a component.)

Step 5 (Λ_K ⊆ L). N = Λ_s ⊕ ⟨F0⟩ since F0 ∉ Λ_s. For K″ ∈ Λ_s, K″_q e0 = μ s₀ s, which is orthogonal to Q0, so the
quaternion part of K″_P vanishes on Q0 (case (ii): K″_q = 0). F0_P = (e0, −e4) and e0 is nonzero on Q0: in case (i)
e0 ∈ s⊥⊥ = span s would force s ∝ e0, impossible for a vector with four nonzero entries; in case (ii) trivially. For
generic K ∈ L, ker K ⊇ Q0 ⊕ 0. If K′ = K″ + tF0 ∈ Λ_K, evaluating K′_P on Q0 ⊕ 0 gives t (e0 · x_q) = 0 for all
x_q ∈ Q0, so t = 0. Hence Λ_K ⊆ Λ_s, and since K ∈ Λ_K, **dim Λ_K ∈ {1, 2}: either Λ_K = ⟨K⟩ (condition (b) of
Theorem 33.3) or Λ_K = Λ_s.**

Step 6 (the lifted subspace). Let U0 = {x_u ∈ R⁸ : (K′_u e4) · x_u = 0 for all K′ ∈ Λ_s}, of codimension ≤ 2, and
 W = {(x_q, x_u) : x_q ∈ Q0, x_u ∈ U0, e0 · x_q = e4 · x_u}.
W ⊆ T: the F0 equation is the last condition; for K″ ∈ Λ_s the quaternion part of K″_P kills Q0 and the octonion part
kills U0. The projection π: W → U0 is onto (Q0 contains a vector with e0 · x_q ≠ 0, Step 5), with kernel of dimension
dim Q0 − 1. Hence dim W = dim Q0 + dim U0 − 1 ≥ 8. In case (i) P ∉ W (e0 ∉ s⊥), so T = W ⊕ ⟨P⟩; in case (ii)
dim W ≥ 9 = dim T and W = T. In both cases T = W + ⟨P⟩.

Step 7 (restrictions). P lies in the radical of K|T for every K ∈ N (K(P) = 0 and K_P · T = 0). For K ∈ Λ_s and
w ∈ W, K(w) = K_q(x_q) + K_u(x_u) = μ(s · x_q)² + K_u(x_u) = K_u(x_u), since x_q ∈ s⊥ (case (ii): K_q = 0). So on
P(T/⟨P⟩) every member of Λ_s is the pullback along the linear surjection π (which descends to T/⟨P⟩ → U0/(U0 ∩ ⟨e4⟩);
e4 lies in the radical of K_u|U0 by the definition of U0) of the form K_u|U0. Pullback along a linear surjection
preserves codimension of zero sets, so the base locus of Λ_s in P(T/⟨P⟩) has the codimension of the base locus of
{K_u|U0 : K ∈ Λ_s} in P(U0).

Step 8 (the coordinator's second point: noncompression gives independence on the lifted subspace). Suppose two
independent K1, K2 ∈ Λ_s had proportional restrictions to U0; then some nonzero K″ ∈ Λ_s has K″_u|U0 = 0, so K″|W = 0
by Step 7, and K″|T = 0 because T = W + ⟨P⟩ with P in the radical. That is compression, excluded by (NC). So the
restriction map Λ_s → Sym²(U0*) is injective and its image is a pencil of dimension 2.

Step 9 (codimension 2). U0 has codimension ≤ 2 in R⁸, and restricting a form of rank r to a codimension-c subspace
leaves rank ≥ r − 2c. Generic K ∈ L has rank K_u ≥ 7 (Step 4), so generic restrictions have rank ≥ 3 and are
irreducible quadrics. Take two independent generic members Q1, Q2 of the image pencil. Z(Q1) is an irreducible
hypersurface; Q2 does not vanish on it (else Q1 | Q2 and, both being quadrics, they would be proportional, contradicting
Step 8). So Z(Q1) ∩ Z(Q2), which is the base locus, has codimension 2. With Step 7 the base locus of Λ_K = Λ_s in
P(T/⟨P⟩) has codimension 2.

Steps 4, 5 and 9 give Theorem 33.3's hypothesis at every curve component; (F1) and (NC) are assumed. ∎

**Exceptional parameter cases, each checked.**
* dim ker φ = 0 (this is (F2)): each Λ_s = φ⁻¹(span ssᵀ) has dimension ≤ 1, so the rank ≤ 1 locus is at most 8
  points and X8 is finite; this recovers Proposition 33.4's first claim.
* dim ker φ = 1: Λ_s = ker φ ⊕ ⟨K_s⟩ for each s with ssᵀ ∈ im φ; up to 8 candidate lines, all through the point
  P(ker φ); each is case (i); the point P(ker φ) (K_q = 0) is a single point of L and does not change Q0 = s⊥.
* dim ker φ = 2 (W_D, W_A both scalar, Codex's case-0 pattern): only Λ = ker φ, case (ii); this is Corollary 33.5 (§2).
* dim ker φ = 3 is impossible (φ(F0) = I₄).
* rank K = 7 on L (rank K_u = 6, case (i), or rank K_u = 7, case (ii)): Step 4 excludes rank K_u = 6 generically on L
  under (F3w); rank K_u = 7 with ker K_u ≠ 0 is exactly the case Corollary 33.5 mishandled (§2), and Step 5 does not
  use ker K_u.
* Isolated points of X8 (including the finitely many points of R6_u): no hypothesis needed in Theorem 33.3.
* (F1) failing: outside the theorem (gradient deficiency, Codex's first obstruction class).

**Remark (what (F3w) cannot be weakened to by this argument).** If R6_u contains a curve C, then X8 ⊇ C exactly when
rank K_q ≤ 2 along C, and the generic rank on C can be 8 with corank_q = corank_u = 2. Step 5 then fails (Q0 is the
kernel of a rank-2 constant-diagonal block and F0 need not separate it). Not pursued; open.

## 2. Corollary 33.5 corrected (proven)

Note 33's Corollary 33.5 claimed L₀ ⊆ Λ_K from the quaternion part alone. That is wrong when rank K = 7: for
K′ ∈ L₀ = ker φ, K′_P = (0, K′_u e4), and K′_P|ker K = 0 also needs K′_u e4 ⊥ ker K_u, which is automatic only when
K_u is invertible (rank 8). The data in note 33 §4 had r = 8 at every certified frame, so its 8 + 5 + 3 verified frames
stand; the general statement did not.

**Corollary 34.3 (replaces 33.5).** If W_D, W_A are both scalar, (F1), (NC) and (F3w) give successful rational roots.
*Proof.* Case (ii) of Theorem 34.1: X8's only possible curve is P(L₀); Step 5 gives the reverse containment
Λ_K ⊆ L₀ from the F0 gradient, so dim Λ_K ∈ {1, 2} and either (b) holds or Λ_K = L₀; Steps 6–9 give codimension 2.
No specialization bound is needed, and the separate rank and proportionality checks of the old statement are implied
by (NC) and (F3w). ∎

## 3. The simple-spectrum criterion (proven; certificate verified)

The relevant plane is P(N) itself, with R6_u pulled back through ψ. Members are K = aF0 + bFD + cFA with
ψ(K) = −aI₈ + M_{b,c}, M_{b,c} = bZ_D + cZ_A. Define Δ(b, c) = disc_x det(xI₈ − M_{b,c}), a binary form of degree 56.

**Lemma 34.4.** Assume (F1) (so dim N = 3 and P(N) is a plane). Then R6_u is finite if and only if Δ ≢ 0, i.e. some
member bZ_D + cZ_A has eight distinct eigenvalues.

*Proof.* (⇐) Let M = M_{b,c} have distinct eigenvalues (b, c real, as certified). The line ℓ = {[sF0 + t(bFD + cFA)]}
⊂ P(N) has ψ = −sI + tM. At t = 0 this is −sI₈, rank 8. For t ≠ 0, M is diagonalizable with distinct eigenvalues, so
corank(−sI + tM) is the number of eigenvalues equal to s/t, at most 1, also for complex (s, t). So ℓ ∩ R6_u = ∅. Every
curve in a projective plane meets every line, so R6_u contains no curve and is finite.
(⇒) If Δ ≡ 0, then for each real (b, c) the real symmetric M_{b,c} has an eigenvalue λ(b, c) of multiplicity ≥ 2,
which for a symmetric matrix is geometric multiplicity, so [λF0 + bFD + cFA] ∈ R6_u. Distinct (b : c) give distinct
points (F0, FD, FA are independent), so R6_u has infinitely many points and, being algebraic, contains a curve. ∎

So (F3w) is exactly "the octonion pencil ⟨Z_D, Z_A⟩ is not everywhere degenerate". The coordinator's caveat is met:
the line is taken inside P(N), and nothing requires ψ to be injective.

**Certificate (verified, exact).** Z_D, Z_A are integer matrices. For integers b, c, if gcd(f, f′) = 1 mod p for the
characteristic polynomial f of M_{b,c} reduced mod p, then disc f ≢ 0 mod p, hence disc f ≠ 0 over Z and M_{b,c} has
simple spectrum over C. This is note 21's Lemma 21.4 with k = 1 (`thm34.ss_cert`). Controls: diag(1..8) certifies;
diag(1,1,3,…,8) does not.

**Corollary 34.5.** At a signed-permutation frame, (F1), (NC) and one integer pair (b, c) with gcd(f, f′) = 1 mod p give
successful rational roots. Under Lemma 34.4, compression can only come from the finitely many points of R6_u
(Corollary 34.2's proof), so (NC) is a finite check once Δ ≢ 0.

## 4. Data (verified per frame; experimental as frequencies)

All runs use existing compute, p = 1000003, targeted sizes (no enlarged sampling).

* **Negative control, Codex's 126,784 order-12 identity exceptions** (`negctl34.py`): 124,312 fail (F1). Of the 2,472
  with (F1), Theorem 34.1 applies to **none**: 2,032 compressed with Δ ≢ 0; 424 compressed with Δ ≡ 0 (no
  certificate in 3 tries, and the line test also fails); 16 not compressed with Δ ≡ 0. No contradiction; the 16 rows
  that note 33 left as "X8 not finite" are exactly the octonion pencil being everywhere degenerate.
* **Lemma 34.4 cross-check**: the simple-spectrum certificate and note 33's line test for finite R6_u agreed on every
  frame tested (0 disagreements in all runs below and in the control).
* **Random aligned frames** (`scan34.py`, 4 frames per labeling): order 12, 100 labelings: Theorem 34.1 applies at
  400/400 frames (Proposition 33.4: 384/400 in note 33's run), all succeed directly; order 20, 100 labelings: 400/400,
  all succeed. Order 28, 40 labelings: 160/160; order 44, 12 labelings × 3 frames: 36/36; all succeed directly.
  Every frame in these runs had (F1).
* **Frames where F2 fails** (the case the theorem adds): order 12, 400 labelings × 12 frames: 197 F2-failing frames,
  Theorem 34.1 applies at 197/197, all succeed directly; order 20, 300 labelings × 12 frames: 92 F2-failing frames,
  92/92, all succeed directly. No contradiction anywhere (a frame where the theorem applies and direct search fails).
* **Structure where Δ ≡ 0** (`commutant.py`): for the 440 order-12 exception rows with (F1) and Δ ≡ 0, the common
  commutant {X : XZ_D = Z_D X, XZ_A = Z_A X} has dimension ≥ 2 in **every** case (dimensions 2, 3, 5, 6, 7, 8), so
  Z_D and Z_A always share a nontrivial orthogonal block decomposition; the 16 non-compressed rows have commutant
  dimension 8 with a skew-symmetric part of rank 2 (a complex-structure-like symmetry). For comparison, among the
  first 400 exception rows with Δ ≢ 0 the commutant is scalar in 273 and larger in 127, so reducibility is necessary
  in this data but not sufficient. Z_D and Z_A never commute in either group.

## 5. Notes 20–23 and universal frame selection (assessment; open)

The weaker octonion condition is, by Lemma 34.4, a simple-spectrum statement for a pencil of Gram matrices:
Z_D = ZᵀZ where Z is the (n − 4) × 8 matrix of ±1 entries (C B_b Cᵀ H)_ii over the octonion rows (rows 0–3 contribute
0), and likewise Z_A with σ. With m = n − 4 ≡ 0 mod 8 and Z = J − 2X (X a 0/1 matrix),
 Z_D = mJ − 2(1sᵀ + s1ᵀ) + 4XᵀX ≡ 2(1sᵀ + s1ᵀ) mod 4, s = Xᵀ1,
so Z_D/2 ≡ 1sᵀ + s1ᵀ mod 2 has rank ≤ 2 over F₂, the analogue of note 22's aligned-frame restriction. It controls
rational eigenvalues only: no odd integer is an eigenvalue (Z_D − τI ≡ I mod 2), and a rational eigenvalue τ ≡ 2 mod 4
has multiplicity ≤ 2 ((Z_D − τI)/2 ≡ I + (rank ≤ 2) mod 2 has rank ≥ 6). An eigenvalue of multiplicity ≥ 5 of an 8 × 8
rational matrix is rational, which is why note 22 could bound high multiplicity; a double eigenvalue can be irrational,
and the restriction says nothing about it. Multiplicity 2 is what Lemma 34.4 must exclude.

* Note 20's Lemma 20.1 and Theorem 20.2 are generic-frame statements over SO(d)^k acting by conjugation on separate
  blocks; here the frame does not act on Z_D by conjugation (it changes Z), and aligned frames are a finite set, so
  "generic frame" arguments do not transfer to Lemma 34.4's condition at aligned frames.
* Note 21's Lemma 21.4 supplies the certificate (k = 1) but no existence statement; Conjecture 21.5 (generic simple
  spectrum at order 24) stayed a conjecture, and note 22 replaced it by μ ≤ 4 precisely because multiplicity 1 was out
  of reach.
* Note 23's Theorem 23.1 is a finite check over 8 × 8 sign blocks; Z here is (n − 4) × 8 and the family grows with n, so
  there is no analogous finite reduction without a new idea.

**Assessment.** A universal frame-selection theorem for Δ ≢ 0 at aligned frames is not accessible with the notes 20–23
machinery: it is at least as hard as the simple-spectrum statements those notes left open. Two routes look more
promising:
 (1) a structural characterization of the degenerate pencils. The order-12 data support:
 **Conjecture 34.6 [withdrawn, false for general pairs; see §9].** If Z_D and Z_A have no common nontrivial invariant subspace (their common commutant is the
 scalars), then some bZ_D + cZ_A has simple spectrum.
 Evidence: 440/440 (experimental, order 12 only). Not proven and not checked against the literature on linear
 spaces of symmetric matrices with repeated eigenvalues; for a real symmetric pencil, Δ ≡ 0 gives (Rellich)
 an analytic two-dimensional eigenspace family E(t), and the missing step is to show E(t) can be chosen constant or
 assembled into a common invariant subspace. If true, Lemma 34.4's condition reduces to irreducibility of a pair of
 Gram matrices of ±1 matrices plus a separate argument for the reducible case, which is a different (and possibly
 more tractable) kind of statement than the simple-spectrum conjectures of notes 20–21;
 (2) the generic-conjugator route (§6), where Theorem 33.2 needs X8 finite rather than Δ ≢ 0 and openness lets the
 conditions be met at different witnesses.

## 6. Generic continuous conjugators (status)

Proposition 33.6 stands: in each irreducible component of the regular frame variety, (E1) independent gradients,
(E2) no compression and (E3) X8 finite are Zariski-open; (E1) holds on a dense open set (note 31, Corollary 31.3). If
(E2) holds at one frame C2 and (E3) at one frame C3 of the same component, they hold together on a dense open set,
and Theorem 33.2 gives success there.

What this phase adds:
* An aligned frame with (F1), (NC) is a witness for (E2) in its component. Lemma 34.4 makes (NC) a finite check once
  Δ ≢ 0, and Corollary 34.2 gives (NC) from (F3).
* (E3) cannot in general be witnessed at an aligned frame, because aligned frames can carry the lines P(Λ_s) of
  Theorem 34.1. But Theorem 34.1 shows that success itself (an open condition, Proposition 33.6) holds at such frames,
  so an aligned witness for success is enough; (E3) is needed only on the generic route.
* **Open.** A proof of (E2) and of (E3) for every regular labeling at n = 8k + 4 ≥ 20. For (E3) on the generic route,
  the natural target is the analogue of Lemma 34.4 for the full 12 × 12 net: X8 finite iff some line of P(N) avoids
  {rank ≤ 8}, which needs a member with all eigenvalue multiplicities of the pencil ⟨F0, K⟩ (relative to F0, an
  indefinite form) at most 3. Not attempted beyond stating it.

## 7. Status

* Proven: Theorem 34.1, Corollary 34.2 (F1 + F3 suffice; F2 is redundant), Corollary 34.3 (replaces 33.5; no
  specialization assumption), Lemma 34.4 (finite R6_u ⇔ some member of ⟨Z_D, Z_A⟩ has simple spectrum), Corollary 34.5.
* Verified: the modular simple-spectrum certificate and its controls; the negative control over Codex's 126,784
  exceptions (no false positive); agreement of the two finiteness certificates.
* Experimental: Theorem 34.1 applies at every sampled aligned frame of orders 12 and 20 with (F1), including every
  F2-failing frame sampled.
* Conjecture 34.6: withdrawn (§9); false for general real symmetric pairs in both readings.
* Open: universal frame selection for Δ ≢ 0 or for (NC) at aligned frames; (E2), (E3) on the generic route; full
  regular-case Target C at n = 8k + 4 ≥ 20.

## 8. Scripts and logs

`scripts/A33`: `thm34.py` (Theorem 34.1 checker, simple-spectrum certificate), `scan34.py` (random aligned frames;
`f2fail` mode restricts to frames where F2 fails), `negctl34.py` (expects Codex's decompressed exception list),
`commutant.py`. `logs/A33`: `negctl34.log`, `s12.log`, `s20.log`, `s28.log`, `s44.log`, `f12.log`, `f20.log`,
`commutant.log`. Paths are hard-coded to `/home/user/tc/A29..A33`, as before.

## 9. Conjecture 34.6 withdrawn (verified counterexamples; added after the coordinator's 07:58Z note)

The coordinator proposed a counterexample; it holds, and a second one shows the "commutant = scalars" reading fails too.
`counterex34.py`, `counterex34.log` (exact mod p; the mod-p commutant dimension is an upper bound for the rational one
and the mod-p dimension of the generated algebra a lower bound).

* **(R) irreducible over R, commutant C.** Realify two integer Hermitian 4 × 4 matrices, X + iY ↦ [[X, −Y], [Y, X]]
  (symmetric because Yᵀ = −Y). Every member of the pencil has every eigenvalue at least doubled, so Δ ≡ 0. Measured:
  commutant dimension 2 (so exactly span{I, J} ≅ C, a division algebra; since the generated algebra is closed under
  transpose it is semisimple, and a division commutant means no common invariant subspace), generated algebra
  dimension 32 (M₄(C) as a real algebra), no simple-spectrum member in 20 random (b, c). This refutes the reading
  "no common invariant subspace ⇒ Δ ≢ 0". The quaternionic Hermitian 2 × 2 analogue (multiplicity 4) is the same
  mechanism and was not run separately.
* **(S) absolutely irreducible, commutant R, still Δ ≡ 0.** Take two copies of the 3 × 3 symmetric block
  b[[0,1,0],[1,0,0],[0,0,0]] + c[[0,0,1],[0,0,0],[1,0,0]] (kernel (0, c, −b) for every (b, c)), add a 2 × 2 symmetric
  block, and apply an integer congruence Sᵀ(·)S (det S ≠ 0 mod p). Every member has a kernel of dimension ≥ 2 for all
  (b, c) (congruence preserves corank), so 0 is a double eigenvalue of every member and Δ ≡ 0; adding a multiple of I
  to both matrices makes them positive definite without changing this. Measured: commutant dimension 1, generated
  algebra dimension 64 (all of M₈(Q)), corank 2 at a random member, no simple-spectrum member in 20 tries. This
  refutes the reading "commutant = scalars ⇒ Δ ≢ 0". The eigenspace moves with (b : c), so no common structure is
  visible to the commutant.

**Consequence.** There is no criterion of the form "irreducible pair ⇒ simple-spectrum member" for general real
symmetric pairs. Δ ≡ 0 has at least three mechanisms: a common block decomposition, a commuting complex or quaternionic
structure, and a moving repeated eigenspace as in (S). Any universal statement for Lemma 34.4 must use the specific form
of Z_D = ZᵀZ, Z_A (Gram matrices of ±1 matrices built from octonion products) and rule out all three. The order-12
observation stands as data only: in all 440 degenerate exception pencils the common commutant is larger than R, which
covers the first two mechanisms; whether the third ever occurs for octonion Gram pencils is untested.
