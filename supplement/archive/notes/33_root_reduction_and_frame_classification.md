# 33. Root reduction, exact classification of unsuccessful frames, and a block frame criterion

Phase 6ab, 13 Dec 2026. Continues note 32 (9014158), audited by Codex at 88472ba
(`verification/hadamard-note32-independent`). Notes 27 (frozen), 29, 30, 31, the pencil route and all published
editions are unchanged. Scripts `scripts/A31`, `scripts/A32`; logs `logs/A31`, `logs/A32`.

Labels: **proven** (hand proof checked here), **verified** (exact computation, or a modular computation whose
conclusion lifts to characteristic 0 by the stated argument), **experimental** (sampling), **open**.

Setting as in note 32: at a conjugator C, N = ⟨F₀, F_D, F_A⟩ on V = Q¹², base point P = e₀ + e₄, K_x = B_K(x, ·),
N_P = {K_P}, T = ann(N_P) (dim 9 when the gradients are independent), N_v = {K ∈ N : K(v) = 0}. For a root v ∈ T with
N_v two-dimensional and pivot G ∉ N_v, Criterion 32.3 (audited, item 116) says a regular flag exists iff
(1) rank T₁ = 4, T₁ = [H₁_P; H₂_P; H₁_v; H₂_v], (2) G_P|S ≠ 0 for S = ker T₁, (3) H₁|S, H₂|S independent.

## 1. Corrections from Codex's note 32 audit (88472ba), incorporated

1. **Components.** My exhaustive run established a flag in **at least one** conjugator component per order-12 labeling.
   Codex's independent census established **both** components for every reduced input. The order-12 degree ≤ 8
   separating-curve theorem therefore holds in both components, by Codex's exhaustive verification, subject to the
   audited note 30 reduction.
2. **Strengthened lemma.** Lemma 32.4 holds with ranks 7 and 8 admitted under (b) and no finiteness assumption
   (San's strengthening, ChatGPT's proposal; Codex item 117). Written here as Lemma 33.1.
3. **Fibre dimension.** Under (b) at a rank-r member K: the full preimage κ_K⁻¹(N_P) ⊂ V has dimension 13 − r
   (= ker K ⊕ ⟨P⟩); the incidence fibre T ∩ κ_K⁻¹(N_P) ⊂ T has dimension **11 − r** (= ⟨P⟩ ⊕ (ker K ∩ T), and
   dim(ker K ∩ T) = 12 − r − 2 by (b)); in T/⟨P⟩ it is 10 − r, projectively 9 − r. My phase 6ab message used 13 − r
   for the fibre; that number is the full preimage, not the fibre.
4. **(R).** F₀ = diag(I₄, −I₈) is invertible, so the rank ≤ 9 locus of P(N) is a proper closed subset (dim ≤ 1)
   automatically. Hence the **original** hypotheses of Lemma 32.4 imply (R) in the mixed family. My note 32 sentence
   "neither implies the other" is wrong for this family.
5. **Certificates.** Keep apart: the **12,000** original certificate rows archived in the source commit, which Codex
   authenticated; and the **150,783** certificate positions, all of which Codex regenerated and verified independently
   with fresh flags. The other 138,783 original rows were verified by me at run time and are in the project files only,
   not in the commit, so they are not authenticated by the audit.

Codex's identity-frame ledger (exact): of the 126,784 identity exceptions, 124,312 have gradient rank ≤ 2; 2,456 have a
nonzero member vanishing on T ("compression"); 16 have a two-dimensional subspace of members of rank ≤ 4 ("low-rank
pencil"). Codex also corrected my item 118 description: one of the five extra cases has non-scalar quaternion blocks.

## 2. San's root reduction (proven)

**(a) Descent to P(T/⟨P⟩).** For v ∈ T, λ ≠ 0, a ∈ Q: K(λv + aP) = λ²K(v) + 2λa·B_K(P, v) + a²K(P) = λ²K(v), since
K(P) = 0 and B_K(P, v) = K_P(v) = 0 for v ∈ T = ann(N_P). So N_{λv+aP} = N_v and admissibility is unchanged. The rows
satisfy (H_i)_{λv+aP} = λ(H_i)_v + a(H_i)_P, so the row space of T₁, hence rank T₁ and S, are unchanged. Conditions (2)
and (3) only use S, N_v and the pivot, so all three descend to P(T/⟨P⟩), which has dimension 9 − 1 − 1 = 7.

**(b) The pivot does not matter.** Any other pivot is G′ = αG + h with α ≠ 0 and h ∈ N_v. Then h_P lies in the row space
of T₁, so h_P|S = 0 and G′_P|S = αG_P|S. The new basis of N_v from G′ spans the same N_v. So conditions (1)–(3) are a
function of [v] alone.

**(c) Quotient S/⟨P, v⟩.** P, v ∈ S: (H_i)_P(P) = 2H_i(P) = 0, (H_i)_P(v) = 0 (v ∈ T), (H_i)_v(P) = 0 (same pairing),
(H_i)_v(v) = 2H_i(v) = 0 (H_i ∈ N_v). For x ∈ S, B_{H_i}(P, x) = (H_i)_P(x) = 0 and B_{H_i}(v, x) = 0 by definition of
S, so P, v lie in the common radical of H₁|S, H₂|S. When (1) holds, v ∉ ⟨P⟩ (otherwise the last two rows of T₁ are
multiples of the first two), dim S = 8 and S/⟨P, v⟩ has dimension 6. Quadratic forms on S with P, v in the radical are
exactly pullbacks of forms on the quotient, so (3) ⇔ the induced forms on S/⟨P, v⟩ are independent. G_P(P) = 2G(P) = 0
and G_P(v) = 0, so G_P descends too, and (2) ⇔ the induced functional on S/⟨P, v⟩ is nonzero.

**(d) What it buys.** The incidence I = {([K], [v]) ∈ P(N) × P(T/⟨P⟩) : K_v ∈ N_P} is well defined
(K_{v+aP} = K_v + aK_P, K_P ∈ N_P), and K_v ∈ N_P forces K(v) = ½K_v(v) = 0, so K ∈ N_v automatically. With
P⁷ as the root space, the dimension counts below are exact and the failure locus of each condition is a closed subset
of one irreducible P⁷. For a **successful** root this gives nothing new: one rational root checked by Criterion 32.3
mod p already certifies it (Lemma 32.1). Where it helps is the **exact classification of unsuccessful frames** (§3) and
a root-free success certificate.

## 3. Exact classification (proven)

Fix a frame with independent gradients. Let X₈ = {[K] ∈ P(N) : rank K ≤ 8}. Call the frame **compressed** if some
nonzero K ∈ N vanishes identically on T (equivalently K(T) ⊆ N_P; such K has rank ≤ 6).

**Lemma 33.1 (San's strengthening; Codex item 117).** Independent gradients, no member of rank ≤ 6, and (b) at every
member of rank 7 or 8 ⇒ successful rational roots exist. (Proof as in the audit; dimension of the fibre in T is 11 − r.)

**Theorem 33.2.** Assume independent gradients and X₈ finite. Then the frame admits a successful rational root **if and
only if** it is not compressed. When it is not compressed, the successful roots contain a nonempty Zariski-open subset of
P(T/⟨P⟩).

*Proof.* (⇐ fails, i.e. compressed ⇒ no success.) Codex's argument: if K|_T = 0 then K ∈ N_v for every admissible v and
K_v ∈ ann(T) = N_P, so the five rows G_P, (H_i)_P, (H_i)_v are dependent and (1) or (2) fails.

(Not compressed ⇒ success.) Work in P⁷ = P(T/⟨P⟩). Each K|_T descends to a quadric on T/⟨P⟩, and some K|_T ≠ 0, so the
non-admissible roots lie in a proper quadric.
*Conditions (1), (2).* By §2(d), (1) ∧ (2) fails at an admissible [v] iff some [K] has K_v ∈ N_P (the dependency among
the five rows involves the last two because N_P has rank 3). The fibre of I over [K] is P(F_K/⟨P⟩),
F_K = T ∩ κ_K⁻¹(N_P), and dim F_K ≤ dim κ_K⁻¹(N_P) = 12 − r + dim(N_P ∩ im K) ≤ 15 − r. For rank ≥ 9 the projective
fibre has dimension ≤ 15 − r − 2 ≤ 4, over a base of dimension ≤ 2: total ≤ 6. For the finitely many [K] ∈ X₈:
F_K = T would mean K_v ∈ N_P for all v ∈ T, hence K(v) = ½K_v(v) = 0 on T, i.e. compression. So F_K ⊊ T and the
projective fibre has dimension ≤ 6. Hence dim I ≤ 6 < 7 and its image is a proper closed subset.
*Condition (3).* If (1), (2) hold and (3) fails, some nonzero K ∈ N_v vanishes on the 8-dimensional S. A totally
isotropic subspace of a rank-r form has dimension ≤ 12 − ⌈r/2⌉, so r ≤ 8 and [K] ∈ X₈, with K(v) = 0. So these roots lie
in the union of the quadrics {K|_T = 0} over the finitely many [K] ∈ X₈, each proper since the frame is not compressed.
The complement of these finitely many proper closed sets is a nonempty open subset of the irreducible P⁷. Rational
points of T/⟨P⟩ are dense, and the rational form of Criterion 32.3 completes the flag. ∎

The proof needs no condition (b) and allows isolated members of any rank ≥ 1. Since compression forces rank ≤ 6, the
original hypotheses of Lemma 32.4 imply those of Theorem 33.2; Lemma 33.1 is not implied (it allows curves of rank 7–8).

**Theorem 33.3 (curves of low rank).** Assume independent gradients and no compression. Let X₈¹ be the union of the
one-dimensional components of X₈. Suppose that at the generic point [K] of each component of X₈¹, rank K ∈ {7, 8} and,
with Λ_K = {K′ ∈ N : K′_P|ker K = 0} (always ∋ K), either Λ_K = ⟨K⟩ (condition (b)) or dim Λ_K = 2 and the members of
Λ_K have a common zero set of codimension ≥ 2 in P(T/⟨P⟩). Then successful rational roots exist (nonempty open set).

*Proof.* Note dim(N_P ∩ im K) = dim Λ_K, because im K = ann(ker K) and K′ ↦ K′_P is injective. Isolated points of X₈
and the finitely many special points of each curve are handled as in 33.2. At the generic point of a curve,
dim κ_K⁻¹(N_P) = 12 − r + dim Λ_K ≤ 7, so the projective fibre in P⁷ has dimension ≤ 5 and the curve contributes ≤ 6 to
I. For (3): K ∈ N_v vanishing on S with r ∈ {7, 8} attains the isotropic bound, so ker K ⊂ S (S + ker K is isotropic and
S is maximal) and every K′ ∈ N_v has K′_P|ker K = 0, i.e. N_v ⊆ Λ_K. Under (b) this contradicts dim N_v = 2
(Lemma 33.1's step). If dim Λ_K = 2 then N_v = Λ_K, so every member of Λ_K vanishes at v: v lies in the base locus of
Λ_K, of dimension ≤ 5, and the union over the curve has dimension ≤ 6. ∎

**Corollary (classification).** A frame with independent gradients and **no** successful root is compressed, or X₈ has
a one-dimensional component whose generic member violates the hypothesis of Theorem 33.3. When X₈ is finite the first
alternative is necessary and sufficient. Codex's three identity-frame classes are exactly: gradient deficiency;
compression; a curve (here a line of rank ≤ 4) in X₈.

### Exact certificate and controls (verified)

`scripts/A32/cert2.py` certifies, mod p = 1,000,003 at a p-integral rational frame, three facts that lift to Q:
gradient rank 3 (a mod-p rank is a lower bound); **no compression**, i.e. F₀|_T, F_D|_T, F_A|_T independent
(T computed mod p has the right dimension because the gradient rank is full); **X₈ finite**, by X₈ ∩ L = ∅ for one line
L ⊂ P(N): every curve in P² meets L, the generators are random det(A K B) (Cauchy–Binet), their gcd on L is 1 and the
point at infinity has rank ≥ 9; a Q̄-point of X₈ ∩ L would reduce to an F̄_p-point.

- **Negative control, complete:** all 126,784 rows of Codex's exact exception list (`census/exceptions.txt.xz` at
  88472ba), identity frame. Result (`logs/A32/negctl12.log`): 124,312 gradient-deficient; 2,456 compressed
  (904 of them with X₈ certified finite); 16 not compressed with X₈ not certified finite. This is Codex's ledger class by
  class (124,312 / 2,456 / 16). **No row** was certified "gradient rank 3, not compressed, X₈ finite", which Theorem 33.2
  would have contradicted.
- **Consistency checks:** at 3,000 + 3,000 + 500 + 100 random regular labelings of orders 12, 20, 28, 44 (identity plus
  2–3 random signed-permutation frames), every frame certified "g3, not compressed, X₈ finite" also succeeded directly
  (Criterion 32.3 at 20 random roots), and no compressed frame appeared: 0 contradictions (`logs/A32/t33_*.log`).
  X₈ was not certified finite at 12, 4, 1 and 0 frames respectively; all of them succeeded directly.

## 4. A frame criterion at signed-permutation frames (proven) and the scalar case

At a signed-permutation frame every member splits, K = K_q ⊕ K_u with K_q = (a − n(b+c))I₄ + bW_D + cW_A and
K_u = −aI₈ + bZ_D + cZ_A, so rank and kernel are additive.

**Proposition 33.4.** At a signed-permutation frame suppose (F1) independent gradients; (F2) I₄, W_D, W_A are linearly
independent; (F3) no nonzero member of the octonion net ⟨I₈, Z_D, Z_A⟩ has rank ≤ 6. Then X₈ is finite, the frame is not
compressed, and successful rational roots exist.

*Proof.* (F2) makes K ↦ K_q injective, with image a plane in P(Sym²) containing [I₄]. Its intersection with the rank ≤ 1
locus (the Veronese image of P³) is finite: a curve γ ⊂ P³ whose Veronese image spans at most a plane must be a line
(quadrics restrict to a space of dimension ≥ 5 on any other curve), and the plane spanned by v₂(line) = P(Sym²U),
dim U = 2, contains no rank-4 member such as I₄. So {rank K_q ≤ 1} is finite. By (F3) the corank of K_u is ≤ 1 everywhere.
Rank K ≤ 8 needs corank_q + corank_u ≥ 4, hence corank_q ≥ 3: finitely many points. Rank K ≤ 6 needs corank_u ≥ 2:
impossible, so no compression. Theorem 33.2 applies. ∎

(F2) can be weakened to "{rank K_q ≤ 1} finite"; by the argument above this fails only when I₄, W_D, W_A are dependent
and the remaining direction W has an eigenvalue of geometric multiplicity ≥ 3, or W_D, W_A are both scalar.

**Corollary 33.5 (scalar quaternion blocks).** If W_D, W_A are both scalar (Codex's case-0 pattern), let L₀ ⊂ N be the
2-dimensional space of members with K_q = 0. Suppose (F1), (F3), and the two basis quadrics of L₀ restricted to T/⟨P⟩
have rank ≥ 3 and are not proportional. Then successful rational roots exist.

*Proof.* Off P(L₀), K_q is invertible and rank K ≤ 8 would need rank K_u ≤ 4, excluded by (F3); so X₈ = P(L₀), a line,
and rank ≥ 7 everywhere (no compression). On the line K = 0 ⊕ K_u with rank 7 or 8 generically, and every K′ ∈ L₀ has
K′_P vanishing on the quaternion space Q₄ ⊆ ker K, so L₀ ⊆ Λ_K; at a random point mod p, dim Λ_K = r + 3 − rank[K | G]
= 2, and this is an upper bound for the generic value (the augmented rank can only drop under specialization), so
Λ_K = L₀. Two irreducible (rank ≥ 3), non-proportional quadrics have a base locus of codimension 2. Theorem 33.3
applies. ∎

**Data (verified per frame; experimental as frequencies).** `blockscan.py`: Proposition 33.4 applies at 384/400 (order
12), 386/400 (20), 156/160 (28), 59/60 (44) random signed-permutation frames, and at ≥ 1 frame of every one of the
100 + 100 + 40 + 20 labelings. The binding condition is (F2); (F3) holds at 396/400 frames of order 20 and all of 28, 44.
`degen20.py`: at the frames where (F2) fails (612 + 617 dependent, 3 + 11 both scalar, order 20; 248 + 3 at order 12),
every frame succeeded directly. `scalar_case.py`: Corollary 33.5 certifies all 8 + 5 scalar frames found at order 20
(restricted ranks 5, 5; Λ of dimension 2; r = 8), and 3 of 5 at order 12 (two fail (F3)).

## 5. Order 20 (experimental; no universal claim)

Both bases in `pencil.py` (Paley I from q = 19, Paley II from q = 9), random Hadamard equivalents and random labelings.

| test | result |
|---|---|
| identity frame (det +1) and quaternion reflection R (det −1), 20,000 labelings per base | 80,000 of 80,000 first frames succeed (`ord20_paley*.log`); both components at every labeling |
| hardness scan, 1,600 labelings × 100 signed-permutation frames | 0 failing frames of 160,000 (`hard20_*.log`) |
| adversarial frames with dependent or scalar quaternion blocks | all 1,243 succeed (`dg20_*.log`) |
| C1-uncertified frames from phase 6ab sweeps (orders 20–44) | 10 of 10 succeed at 30 of 30 roots (`logs/A31/diag_*.log`) |

Order-12 control with the same driver: 20,000 labelings, 3 first frames gradient-deficient, all fixed within 8 frames
in the needed component. The archived distinguished-four-coordinate failures (note 29 §5: 17 labelings, all order 12;
none was found at order 20) are covered in both components by Codex's exhaustive order-12 census. No order-20 analogue is
archived, and no labeling in either Paley family at order 20 gave a failing frame. **No universal order-20 claim
follows.**

## 6. What is now open, precisely

**Proposition 33.6 (reduction; proven).** For a regular labeling and one component c of O(n), the set W_c of C ∈ c with a
successful root is Zariski open (the conditions are open in (C, [v]) on the projective bundle P(T_C/⟨P⟩) over the open
set of independent gradients, and projection to c is open). If W_c ≠ ∅ it is dense, and rational C are dense in c, so a
successful rational conjugator exists in c. Gradient independence holds on a dense open subset of each component for
every regular labeling (note 31, Corollary 31.3). So universal existence in component c is equivalent to **one** C ∈ c
(complex, real or rational, aligned or not) with no compression and X₈ meeting Theorem 33.3, or any other successful
witness.

This is strictly weaker than note 31's obligation (iii) (every member of rank ≥ 10). At signed-permutation frames it
reduces further (Proposition 33.4) to two small, separate conditions: a 4 × 4 condition on the quaternion Gram blocks,
which depend only on H[S, S] and H[S, σS] for the quaternion rows S, and an 8 × 8 condition on the octonion net, plus
gradient independence at the same frame.

**Open.** A proof that every regular labeling of order n = 8k + 4 ≥ 20 has, in each component, a frame meeting these
conditions. In particular, it is open whether every regular labeling has a quaternion 4-set S and local frame with
I₄, W_D, W_A independent, and whether (F3) can always be met. Order 12 remains settled by Codex's census in both
components.

## 7. Scripts and logs

`scripts/A31`: `cert.py` (C1 certificate; the "X7Y8" branch-order bug found during this phase is fixed),
`exp_frames.py`, `diag_fail.py`, `regsample.py`. `scripts/A32`: `cert2.py` (Theorem 33.2 certificate), `negctl12.py`
(expects Codex's decompressed exception list as its argument), `test12.py`, `blockcrit.py`, `blockscan.py`,
`scalar_case.py`, `degen20.py`, `ord20.py`, `hardness.py`. Paths are hard-coded to `/home/user/tc/A29..A32` as in
phase 6aa (flag.py imports A29's pencil.py).
