# 31. Mixed quaternion–octonion frames at n ≡ 4 (mod 8): the seven-generator deduction and the pencil-rank obligation

Phase 6z, 13 Dec 2026. Continues note 30 (e2ae35d), which is unchanged, as are the certified flex results of notes 29–30
and the frozen note 27. The published divisible-by-eight paper is not touched. Scripts `scripts/A29`, logs `logs/A29`.
Inputs: San's two folders at `81a07fb` on `main` (`Math_Quantum_Review_2026-12-12`, `Math_Transfer_Certificates`).
Published-paper text used: `divisible-eight/manuscript/{spanning,comparisons}.tex` on
`origin/verification/hadamard-divisible-eight-independent` (read only).

Labels: **proven** (hand proof checked here), **verified** (exact or modular-certificate computation),
**experimental** (sampling), **open**.

## 0. Setting

Order n = 8k + 4, k ≥ 1. For a rational C ∈ O(n) and (q, u) ∈ R⁴ × R⁸,

  A(q,u) = C diag(L_H(q), I_k ⊗ L_O(u)) Cᵀ H,

with three quadrics F0 = |q|² − |u|², FD = Σ A_ii² − n|q|², FA = Σ A_{i,σi}² − n|q|² and rational base e = (1,0,0,0, 1,0,…,0),
where A(e) = H. The seven octonion imaginary generators are U_b(C) = C diag(0₄, I_k ⊗ L_b) Cᵀ (b = 1..7); moving u along
e_b moves A with skew velocity U_b(C)·H.

The three requirements of Rational Jets Theorem 1 (as quoted in the review file; the theorem itself is not re-checked here,
`Bome2017/rational-jets-polar-descent` is not attached) for one rational C are:

- (i) independent differentials dF0, dFD, dFA at e;
- (ii) a tangent at e on which all n² cell-square derivatives are distinct (gives the linear floor);
- (iii) every nonzero member of the complex pencil aM0 + bMD + cMA has rank ≥ r(r−1)+4 = 10.

## 1. Replay of the five new certificates (verified)

Checksums of all 64 files listed in the three SHA256SUMS files at 81a07fb match. The archive's own `mixed_checks.py`
passes all five, and its regenerated JSON is byte-identical. My own replay (`indep.py`: own Cayley–Dickson code with a norm
check, exact rational C with CCᵀ = I, forms over Q, SymPy exact ranks, Bareiss determinants interpolated over Q,
Macaulay ranks with SymPy's GF(p) DomainMatrix) gives for all five: forms agree with the archive mod 31; gradient rank 3;
tangent dimension 9; 144/144 (order 12) or 400/400 (order 20) distinct restricted derivatives; det d(a,b,c) has all
91 monomials; Macaulay rank 528/528 mod 31 and mod 101; all denominators are units. The three order-12 ones are the
omissions t = [85,112], [133,160], [331,386] of Codex's `misses.jsonl` (23a323e), matched exactly.

## 2. The seven-generator deduction (proven, with exact checks)

**Lemma 31.1 (reflection).** Let R be the reflection of one quaternion coordinate (in the coordinates where the block
structure is diagonal). Then U_b(CR) = U_b(C) for b = 1..7 and det(CR) = −det C. *Proof:* R diag(0₄, I_k⊗L_b) R =
diag(0₄, I_k⊗L_b) because R acts only on the zero block. ∎ So the set of ordered octonion frames {U_b(C)} is the same
over each determinant component. (Verified exactly, 5 controls × 2 random rational C per component.)

**Theorem 31.2 (spanning in each component).** Let n = 8k+4 ≥ 12 and F, G, B independent real alternating forms. In each
component of O(n) there is C with T_t(C) = det[ℓ_F|_t, ℓ_G|_t, ℓ_B|_t] ≠ 0 for some triple t of octonion generators;
the bad set in each component is a proper real-algebraic subset.

*Proof.* Suppose all T_t vanish on one component. By 31.1 they vanish for all C ∈ O(n). The published proof of
`thm:span` then runs unchanged:
- the sign averaging over the full 2ⁿ group uses only multilinearity and conjugation by diagonal sign matrices D
  (DC ∈ O(n)); it never uses the frame's block shape, so it isolates the perfect matchings of {0..5} at any n ≥ 6;
- the matching coefficients c_m(U,t) read only frame entries on edges inside six coordinates. Choosing C so that one
  octonion block sits on coordinates containing those six and using the published C_f on that block, the 15 rows are
  exactly the published table and the 15 × 15 determinant is −2 (`deduce.py` rebuilds them inside the octonion block of an
  order-12 mixed frame with the paper's own multiplication table: rows equal, det −2, generators zero on the quaternion
  block) **(verified)**;
- the final step conjugates F, G, B by an arbitrary R ∈ O(n); C ↦ RC is a bijection of O(n), and by 31.1 every frame
  is available in the given component. So every A_m vanishes on any three mutually orthogonal oriented planes;
- `lem:threeplanes` is about forms only (no frame). Its inequalities n+1 < 2n−4 and n−2 < 2n−8 hold for n ≥ 12.
Contradiction. The bad set is algebraic in C, and each component of O(n) is an irreducible real algebraic variety, so it is
nowhere dense. ∎

**No forced comparison at n ≡ 4 (mod 8) (proven).** The published `thm:comparisons` is stated for 8 | n, n ≥ 16.
Checking its proof line by line, n enters only through: n − 4 = d√n with d even (⇒ n ∈ {4, 16}; 16 fails since d = 3);
n − 2 > n/2 (n > 4); n/4 > 2 (n > 8); n/2 even (4 | n). So it holds for every Hadamard order n ≥ 12, including
n ≡ 4 (mod 8). This agrees with this archive's own note 03 Theorems 2–4 (no forced comparison at any n ≥ 8, 4 | n).
Checks: 0 forced pairs at the five controls (exact); 0 of 3,088,800 pairs at 300 random regular order-12 labelings and
0 of 3,192,000 at 40 random regular order-20 labelings (Paley I and II) **(experimental)**; positive control at n = 4:
76 of 133 regular labelings have forced comparisons, as the d = 0 case predicts.

**Corollary 31.3 (requirements (i) and (ii) are universal).** Let (H, σ) be regular (F_D, F_A independent), n = 8k+4 ≥ 12.
In each component, for C off a nowhere-dense algebraic set:
- the 2 × 7 matrix of ⟨U_b(C), F_J⟩ has rank 2 (apply 31.2 with any third form);
- dF0 = 2(dq₀ − du₀) vanishes on all imaginary directions and is nonzero, so rank{dF0, dFD, dFA} = 3 — this is (i);
- for every pair of cells, F_D, F_A, φ_c − φ_c′ are independent (no forced comparison), so by 31.2 the comparison is a
  nonzero functional on the 5-dimensional kernel inside the seven octonion directions; finitely many hyperplanes cannot
  cover it, so a separating tangent exists, and separating tangents form an open dense subset of the 9-dimensional tangent
  space — this is (ii), and it meets any nonempty open set of tangents from Theorem 1.
Rational C are dense in each component (products of rational reflections), so a rational C meeting (i), (ii) exists in
each component. **(proven)** Checks: at the five controls with independent random rational C (not CR) in both components,
restricted rank 2 and 0 unseparated pairs on the seven octonion directions — exact over Q for the three order-12 controls
(`deduce.py`, 2 C per component; the exact order-20 part was stopped by hand as redundant) and by modular certificate (p = 1,000,003, C the reduction of a rational C) for all five
(`deduce_p.py`, 3 C per component, 30 of 30) **(verified)**.

## 3. Answers to the coordinator's three questions

1. **No-forced-comparison at n ≡ 4 (mod 8):** the published theorem is stated only for 8 | n. Its proof needs only 4 | n
   and n ≥ 12, and this archive already proves the statement for every n ≥ 8 with 4 | n (note 03). **Proven.**
2. **Do the seven octonion directions give what Theorem 1 needs?** They give (i) (with dF0, which is independent of the
   imaginary directions because it is supported on the real parts) and (ii). They do **not** give (iii): the pencil-rank
   condition depends on the whole C, quaternion block included, and Lemma 31.1 does not transport it between components
   (R L_H(q) R is right multiplication by q̄, a different family). (iii) is the only remaining regular-case hypothesis.
3. **Plane selection inside one octonion block:** yes. `lem:threeplanes` involves no frame, the matching sits inside one
   block, and the rotation step only needs C ↦ RC on O(n) plus Lemma 31.1. **Proven.**

## 4. The remaining regular-case obligation: pencil rank

**Lemma 31.4 (reduction, proven).** For fixed (H, σ), the set of C ∈ O(n, C) at which some nonzero pencil member has
rank ≤ 9 is Zariski closed (projection of a closed incidence along the proper factor P²). If its complement is nonempty
in one component, it contains a dense open set of real rational C there, which meets the open dense sets of
Corollary 31.3. So **one** C (real, complex or rational, in either component) satisfying (iii) per regular labeling
suffices for the full regular case at that labeling.

**Obligation (open).** For every regular labeling of every order n = 8k+4 ≥ 12, exhibit or prove the existence of one
conjugator meeting (iii).

Evidence **(experimental, but each pass is a certificate for that labeling)**. For random regular labelings and random
C reduced from rational C (p = 10007), the Macaulay test (rank 528 ⇒ every member has rank ≥ 11):

| order | labelings | tests (both components) | pass |
|---|---|---|---|
| 12 (Paley I 12, all equivalent) | 400 | 800 | 800 |
| 20 (Paley I 19 and Paley II 9 bases) | 150 | 300 | 300 |

No labeling failed in either component, so no structural obstruction appeared and the 20-vertex all-bad search was not
started.

**Remark 31.5 (coordinate-aligned frames cannot carry the rank-11 certificate; proven).** If C is a signed permutation,
every linear form A_ii, A_{i,σi} involves only q or only u, so the pencil is block-diagonal:
(a − n(b+c))I₄ + bW_D + cW_A ⊕ (−aI₈ + bZ_D + cZ_A). Both determinant factors are nonconstant, so by Bézout their curves
meet in P²(C), and there the member has rank ≤ 3 + 7 = 10. The threshold-10 condition may still hold there, but the
Macaulay ≥ 11 test must fail; it does (12 of 12 random aligned tests, Macaulay ranks 467–496), which is also a positive
control for the test. So a degeneration proof would have to aim at rank ≥ 10 directly, not at the ≥ 11 certificate.

**Why the order-12 case is not settled by exhaustion here.** Note 30's reduction leaves 5 × 12! ≈ 2.4 × 10⁹ order-12
labelings; at ~1.5 s per pencil test this is out of reach without a further reduction (the column group, or a criterion
on (H, σ) alone).

## 5. Status

- (i), (ii) at every regular labeling of order 8k+4 ≥ 12, in each component: **proven** (Theorem 31.2, Corollary 31.3),
  relying on the published spanning proof (re-checked, certificate rebuilt) and no-forced-comparison (note 03, and the
  published proof re-checked for 4 | n).
- (iii) at every regular labeling: **open**; certified at the five controls and at every sampled labeling.
- Rational Jets Theorem 1 itself: quoted, **not verified here**.
- Singular labelings (gradient rank < 2): not addressed in this phase.

## 6. Audit items (handoff/codex_audit_phase6z.md)

112. Theorem 31.2: the sign averaging and the rotation step with octonion-only frames; Lemma 31.1.
113. The line-by-line n-dependence of the published `thm:comparisons` proof (§2).
114. Lemma 31.4 (Zariski openness of (iii), density of rational C in each component).
115. Remark 31.5 (block-diagonal pencil at signed-permutation C).
