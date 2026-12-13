# 32. Direct polar-descent flags for the mixed family: replay, the lift, the three-condition criterion, and order 12 by exhaustion

Phase 6aa, 13 Dec 2026. Continues note 31 (f1b2a86), which is unchanged, as are note 30, the certified flex results of
notes 29–30, the frozen note 27 and every published edition. The geometric pencil route of note 31 §4 is kept as an
alternative; this note replaces it as the primary target by the existence of one successful flag per labeling.
Scripts `scripts/A30`, logs `logs/A30`. Input: San's `mixed_polar_flag_order12.py` (04:41Z, sha256 e9bc6156…2aae).
Manuscript read: `Bome2017/rational-jets-polar-descent` at 853961f (Rational Jets v1.1.0), `manuscript/main.tex` and
`manuscript/descent.tex`.

Labels: **proven** (hand proof checked here), **verified** (exact or modular-certificate computation, with the lift of
§3), **experimental** (sampling), **open**.

## 0. Setting

As in note 31 §0: order n = 8k+4, twelve homogeneous variables (q, u) ∈ R⁴ × R⁸, A(q,u) = C diag(L_H(q), I_k⊗L_O(u)) Cᵀ H,
quadrics F0 = |q|² − |u|², FD = Σ A_ii² − n|q|², FA = Σ A_{i,σi}² − n|q|², base e = (1,0,0,0,1,0,…,0) with A(e) = H.
The number of variables is 12 for every n, so every object below is a 12 × 12 symmetric matrix.

## 1. What Rational Jets v1.1.0 actually says (checked against the source, not ChatGPT's reading)

(a) Condition (R), `main.tex`: for r ≥ 2 there is L ≥ r(r−1)+4 with
dim{[F] ∈ P(E) : rank F ≤ L − d} ≤ r − 1 − d for d = 1, 2, …, "a negative upper bound requires emptiness". For r = 3,
L = 10: rank ≤ 9 locus of dimension ≤ 1, rank ≤ 8 locus of dimension ≤ 0, rank ≤ 7 locus empty. The text adds that (R)
holds when every nonzero geometric combination has rank ≥ r(r−1)+4 = 10. **San's statement is exact.** The rank ≥ 11
Macaulay certificate of note 31 is therefore stronger than (R) needs.

(b) What the construction uses, `descent.tex`. Lemma "Polar step" has no rank hypothesis: it needs v ∈ T, a pivot G with
G(v) ≠ 0, and a rational curve D in W' = ∩_{H∈E'} ker B_H(P,−), annihilated by E' = {F : F(v) = 0}, with D(0) = v and
B_G(P, D'(0)) ≠ 0. The paragraph after it defines a successful flag (independent current differentials, nonzero pivot
evaluations, transversality to the preceding pivot, nonzero leaf pairing) and says "Iterating (double) r−1 times
starting at degree two proves the bound 2^r once the flag exists." §"Rational dependence on the input" ends: "This
argument needs the rank stratification to find a flag, but no rank-stratum computation is required to move it."
**So the ascent formulas need only a successful flag; (R) is used only to prove that flags exist (Lemma "eval" and the
induction).** I re-derived the polar step and the leaf formula e = 2B_F(p,u)u − F(u)p, π_e(y) = y − F(y)e/(2B_F(y,e)):
both are short identities and hold as stated **(proven)**.

(c) San's steps 1–5 are exactly the r = 3 instance of that definition **(proven)**: level 0 is (E, P = e, v, G0);
level 1 is the child system {H1, H2} on W' at the point v, whose differentials are independent on W' iff the four rows
B_H1(P,−), B_H2(P,−), B_H1(v,−), B_H2(v,−) are independent; the child tangent w needs B_G0(P,w) ≠ 0 (transversality)
and (H1(w), H2(w)) ≠ (0,0) (otherwise the line shortcut); level 2 is the single quadric J on
W2 = W' ∩ ker B_J(v,−) at the point w (J(w) = 0 by construction, and w ∈ W2 because G1 ∈ span(H1,H2)); rank 4 after
appending B_J(w,−) says J has a nonzero differential on W2 (so a leaf vector u with B_J(w,u) ≠ 0 exists), and rank 5
after appending B_G1(v,−) says some leaf tangent z has B_G1(v,z) ≠ 0 (transversality at level 1). Leaf degree 2, two
ascents: common degree ≤ 8.

## 2. Replay of the attached curve (verified)

- San's script, run as is in its own directory with assertions on (`upload_run.log`, 5.6 s): every assertion passes;
  rank tests 3, 4, 5; 144 distinct cell-square derivatives; numerator and denominator degree 8 and 8; largest
  coefficient 131,793 bits.
- My own check (`verify_curve.py`: own Cayley–Dickson code, exact CCᵀ = I, integer generators den²·C B Cᵀ H, the curve
  read from the dumped numerator): the curve X(t) has degree 8; at the 17 points t = 0..16 it satisfies F0 = 0,
  Σ X_ii² = Σ X_{i,σi}² = 12|q|²·den⁴ and XXᵀ = 12|q|²·den⁴·I exactly, so these degree-≤16 identities hold identically;
  Cnum(0) is a nonzero multiple of e, so X(0) ∝ H.
- Along the curve the linear floor is positive but small. The parameter scale is about 2^8237, so small t means
  t = 2^-8240·10^-k. For k = 2, 4, 6: all 144 entries nonzero and all 144 squares distinct, Δ/F = 1.1e-5, ≈1e-6,
  9.8e-7. The exact first-order limit (`floor_limit.py`, 144/144 distinct first derivatives) is Δ/F → 2^-20.0 =
  9.86e-7, matching. A small floor is expected at a conjugator this close to a signed permutation; it says nothing
  about the best floor for omission 85.

## 3. The modular-to-rational lift (proven), and the pivot check at every chart (verified)

**Lemma 32.1.** Let p be a prime, C a rational orthogonal matrix with p-integral entries, and suppose the reduction mod p
of the three forms has a successful flag (v̄, w̄, choices) in the sense of §1(c). Then the forms over Q have a successful
flag whose vectors reduce to v̄, w̄.
*Proof.* The tangent rows at e are p-integral and have a pivot minor that is a unit mod p, so the chart
V_B = c, V_I = −J_I^{-1}J_B c (descent.tex (chart)) with c the lifted free coordinates of v̄ gives a p-integral v ∈ T
reducing to v̄. Then G0(v) reduces to G0(v̄) ≠ 0, so H_i = F_i − F_i(v)G0/G0(v) are p-integral and reduce to the modular
H̄_i. Repeat with the four-row matrix (unit pivot minor mod p) to get w. Every later quantity is a polynomial in
p-integral data divided by units, and every condition is "some minor or value is nonzero"; a p-integral rational
with nonzero reduction is nonzero, and rank over Q ≥ rank of the reduction. The leaf vectors may be taken from the
rational kernels, since only their pairings must be nonzero. ∎

Applied to San's script (`pivots/instrumented.py`, `pivots.log`): C is p-integral with det(I+K) ≡ 1; the v-chart pivot
minor is 4 and the w-chart pivot minor is 15 mod 101; G0(v) ≡ 94, G1(w) ≡ 98; the pivot minors of W2, T2 and T2 + B_G1(v,−)
are 30, 3 and 27; v and w reduce to vmod and wmod; the leaf vectors s, u are p-integral with pairings 91 and 9.
**Every pivot minor is a unit at every successive chart, not only the first (verified).** The script reaches the later
choices through exact rational kernels, not charts, which is allowed by the lemma.

Consequence. A pass of the modular test at a signed permutation, or at a product of reflections in integer vectors whose
norms are units mod p, is a certificate for the corresponding rational C. So each pass below is **verified** for its
labeling, not merely sampled evidence.

## 4. From one flag per labeling to the full regular case (proven)

**Proposition 32.2.** Fix a regular labeling (H, σ) of order n = 8k+4 ≥ 12. If one rational C (in either determinant
component) carries a successful flag, then there is a rational C' in the same component and a rational curve of common
degree ≤ 8 through e whose image A(q(t),u(t)) passes through H with all n² cell-square derivatives distinct.
*Proof.* Let Z be that component and 𝒯 = {(C, v) : C ∈ Z, dF0, dFD, dFA independent at e, v ∈ T_C}, a vector bundle of
rank 9 over a nonempty open subset of the irreducible Z, hence irreducible. By the moving-chart argument (descent.tex
§"Rational dependence"; Lemma 32.1 is its modular form) the pairs carrying a successful flag form an open subset of 𝒯,
nonempty by hypothesis. By note 31 Corollary 31.3(ii) the pairs whose tangent separates all n² cell squares form a
nonempty open subset of 𝒯 in each component. Two nonempty opens of an irreducible variety meet, and Z is rational
(Cayley), so the intersection has rational points. Apply the polar step twice. ∎

So the regular case of the mixed route reduces to: **for every regular labeling, exhibit one conjugator with a
successful flag.** No rank-stratum computation is needed.

## 4a. Exact speed for a prescribed derivative (verified; Codex's correction at 77204dd)

The two polar ascents rescale the derivative. With hats for the lifted rational data and ŝ the leaf derivative,
X′(0) = a₀a₁·v̂, where a₁ = −2B_{G₁}(v̂, ŝ)/G₁(ŵ) and a₀ = −2B_{G₀}(e, ŵ)/G₀(v̂). Replacing t by t/(a₀a₁) gives
exactly the prescribed derivative v̂; for the original tangent v, v̂ = c·v with c the primitive-scaling constant.
On San's curve the identity X′(0) = a₀a₁·v̂ holds in exact arithmetic, and my a₀ (a 1,344-bit integer) and a₁
(6,878-bit numerator, 173-bit denominator) equal Codex's `speeds.json` exactly **(verified)**. Higher-order jets are
outside this note, as in Codex's audit. Files: `scripts/A30/speed_check.py`, `logs/A30/speed_check.log`,
`logs/A30/speeds_own.json`, `logs/A30/speeds_codex.json`.

## 5. Independent flag tester and sampling (verified per labeling, experimental as a universal statement)

`flag.py` implements §1(c) from scratch over GF(p) (own forms, own kernels and ranks; random v, random basis of E, random
w, random G1). Cost: about 0.7 ms per (labeling, frame) in Python, against about 1.4 s for the Macaulay test of note 31,
so about 2,000 times cheaper.

| inputs (p = 101) | frames per input | result |
|---|---|---|
| the 5 controls (three order 12, two order 20) | 40 aligned + 40 random, each component | 800/800 |
| 1,000 random regular order-12 labelings | aligned and random, each component | 4,000/4,000 |
| 300 random regular order-20 labelings (Paley I 19, Paley II 9) | same | 1,200/1,200 |
| 100 order 28 (Paley II 13), 60 order 36 (Paley II 17), 40 order 44 (Paley I 43) | same | 800/800 |

Failures of single attempts were rare random-choice failures (G0(v) = 0 or B_G0(P,w) = 0, about 1/p) and were retried.
Negative controls fail as they must: σ = identity (FA = FD) fails at the gradient; a three-quadric system supported on
4 of the 12 coordinates fails every attempt (its only tangent at e is radial); the order-4 analogue with no octonion
block fails at the gradient. (One run labeled order 28 in `flag_random.log` used Paley I with q = 27, which is not
Hadamard; it is superseded by `flag_random_28_44.log`.)

## 5a. San's three-condition criterion (proven), checked against a child search (verified on samples)

Fix the root tangent v ∈ T and a pivot G ∈ N with G(v) ≠ 0, where N = ⟨F₀, F_D, F_A⟩ and P = e. Let H₁, H₂ be the
corrected forms (they span N_v = {K ∈ N : K(v) = 0}), T₁ = [H₁_P; H₂_P; H₁_v; H₂_v] and S = ker T₁.

**Criterion 32.3.** A successful regular flag continuing (v, G) exists iff (1) rank T₁ = 4, (2) G_P|S ≠ 0, and
(3) H₁|S and H₂|S are linearly independent quadratic forms.

*Necessity (relative to the fixed (v, G)).* (1) is part of the five-row criterion, and the child w must lie in S with
G_P(w) ≠ 0, which needs (2). If (3) fails, then H₁|S = 0, or H₂|S = cH₁|S. For w ∈ S, J = h₂H₁ − h₁H₂ (h_i = H_i(w))
then restricts to 0 on S, so J_w|S = 0 and the five-row rank is 4.

*Sufficiency, characteristic 0.* By (3), H₁|S ≠ 0 and φ = H₂/H₁ is nonconstant on S. On S,
dJ_w = h₂dH₁ − h₁dH₂ = −h₁²·dφ_w, and dφ ≠ 0 on a dense open set. Avoid the proper hypersurfaces {H₁ = 0} and
{G_P = 0} (the latter is proper by (2)). Then J_w|S ≠ 0, which is the five-row rank 5.

*Sufficiency over F_p, p > 6.* Put Ω = H₁dH₂ − H₂dH₁ on S (coordinates from a basis of S), with cubic components.
If Ω = 0, write H₁ = ga and H₂ = gb with g = gcd and a, b coprime of degree d. Then a∂_ib = b∂_ia for all i, so a | ∂_ia,
which forces ∂_ia = 0. Euler's relation gives d·a = 0, so d = 0 when p ∤ d (p > 2 suffices), and H₂ = cH₁,
contradicting (3). So some component Ω_i ≠ 0, and Φ = Ω_i·H₁·G_P is a nonzero form of degree 3 + 2 + 1 = 6 on S.
By Schwartz–Zippel at least a 1 − 6/p fraction of w ∈ S(F_p) has Φ(w) ≠ 0. Any such w has H₁(w) ≠ 0 and
G_P(w) ≠ 0, and −dJ_w = Ω_w ≠ 0, so J_w|S ≠ 0 (2J_w = dJ_w since p ≠ 2) **(proven)**. Codex's audit and the
coordinator's hand check reach the same conclusions.

The criterion replaces the search over child tangents by three linear-algebra checks on S (`crit3` in `flag.py`). It
was compared with an explicit child search at the same (v, G) on 3,600 root choices: 300 order-12 and 100 order-20
labelings at p = 101, and 200 order-12 labelings at p = 7, each at one aligned and one random frame with 3 roots.
Every root choice that passed the criterion had a child; every root choice that failed it failed at G(v) = 0, where
neither applies; there were no disagreements **(verified on these samples)**. Log: `logs/A30/crit3_vs_child_search.log`.
My tester also checks the sixth row (G₁_v); that row has never failed, in any run.

## 6. Order 12 by exhaustion (verified)

Reduction (note 30 §5, audited as item 110). Every labeled order-12 Hadamard matrix is equivalent under row and column
signs and simultaneous relabeling to (HΠ, σ′), H the fixed Paley matrix, Π ∈ S₁₂, σ′ one of 5 orbit representatives.
For the mixed family these moves only move the conjugator: relabeling by R sends (X, σ, C) to (RXRᵀ, σ^R, RC) with
identical forms, and X = D₁YD₂ gives A = D₁·((D₁C)M(D₁C)ᵀY)·D₂ with the same cell squares, so identical forms for
(Y, D₁C). Since §4 needs only one conjugator per labeling, it suffices to find, for each of the 5 × 12! pairs, one
aligned frame (signed permutation) with a successful flag **(proven)**.

`ex12flag.c` runs over all pairs with p = 1,000,003: test regularity (the integer Gram criterion of `pencil.py`), try
the identity frame (up to 8 attempts), and if that fails try up to 19 random aligned frames. Signed permutations are
integral, so each pass lifts by Lemma 32.1. Every 100,000th identity-frame certificate and every certificate that needed
another frame is written out and re-verified by `verify_cert.py`, an independent Python check built on `flag.py`'s
forms. Validation before the full run: 5,817 certificates from a 40-second trial (including 1,000 with a second frame)
all re-verified; the trial's first-frame failures were all at the gradient (regular labelings whose identity frame has
dependent differentials), and other aligned frames pass there.

**Results (verified).** The run finished at 06:24 UTC: 60 blocks (5 σ representatives × 12 first images, 11! = 39,916,800
labelings each), together 2,395,008,000 = 5 × 12! pairs.

| outcome | pairs |
|---|---|
| nonregular | 0 |
| passed on the first identity-frame attempt | 2,394,876,433 |
| passed after retries | 131,567 |
| of these, needed a second aligned frame | 126,784 |
| failed every frame | **0** |

Failed attempts by stage, over all retries: gradient 124,320; rank4 14,912; B_G0(P,w) 7,099; G0(v) 2,420; rank after
J_w 128; child evaluation 0; rank after G1_v 0. The fail files are empty. All 150,783 written certificates (23,999
identity-frame samples and all 126,784 second-frame certificates) were re-verified by `verify_cert.py`, with no
failure. Each pass is at an integral signed-permutation conjugator with p = 1,000,003, so Lemma 32.1 lifts it to a
rational flag.

*Regularity (correction of emphasis, 13 Dec 07:00Z).* The census tested regularity at **every** one of the 2,395,008,000
reduced inputs, before any flag test, and none was singular. The "nonregular 0" row is a count over all inputs, not
only over the labelings that passed. The C test (`regular()` in `ex12flag.c`) is the integer Gram criterion of
`pencil.py`, transcribed term by term; I checked the transcription line by line. An independent Python cross-check
(`scripts/A31/regsample.py`, `pencil.py`'s `regular` copied verbatim) found 0 singular inputs among 100,000 random
reduced inputs, 20,000 per σ representative. Subject to the audited note 30 reduction, the census therefore covers
**every** labeling of order 12, and every one of them is regular.

*Inputs (verified).* The census read `h12.txt` (sha256 1ab192c1…) and `sig.txt` (sha256 fa5df948…, five fixed-point-free
involutions). These bytes are identical to the copies Codex audited in `phase6y-audit/inputs/scripts/A28/` on
`verification/hadamard-note30-independent` (71952e7). That audit verifies the single equivalence class, the sign
invariance and the five involution orbits of sizes 5,940, 1,584, 1,980, 495 and 396, which cover all 10,395 involutions.
The order-12 result depends on that audited reduction.

*Orientation (correction).* Each labeling gets a flag at **one** frame: the identity frame or a random signed
permutation, of either determinant. So the census gives a successful flag in **at least one** conjugator component per
labeling. That is what Proposition 32.2 needs for generic separation in that component, and it is what the universal
order-12 floor needs. It does **not** give flags in both components. I make no claim for the second component without
a separate proof.

With Proposition 32.2 and the reduction above: **every labeling of order 12 is regular and carries a successful flag,
and hence a rational degree-≤ 8 curve with separating derivative, in at least one conjugator component (verified, by
exhaustion; depends on the audited note 30 reduction)**.

Limits. This is a finite computation, not a hand proof, and it covers order 12 only. The identity-frame certificates are a
1-in-100,000 sample; the other identity passes are attested by the C program, which this run does not re-check line by line.
Logs: `logs/A30/ex12flag.log`, `logs/A30/ex12_verify_certificates.log`; certificate sample (first 100 lines of each
file) `logs/A30/ex12_certificates_sample.tar.xz`. The full certificate set (18.6 MB, sha256 6bbc604a…9727) is kept in
the project files, not in git.

## 7. Independence of the restricted quadrics on aligned frames (Lemma 32.4 proven; frame choice open)

Work at one frame over the algebraic closure. Consider these hypotheses:
(i) the gradients F₀_P, F_D_P, F_A_P are linearly independent;
(ii) no nonzero member of N has rank ≤ 7;
(iii) the rank-8 members are finitely many points of P(N), and each such K satisfies
(b): the map N → (ker K)*, K′ ↦ B_{K′}(P, ·)|ker K, has kernel exactly ⟨K⟩.

**Lemma 32.4.** Under (i)–(iii), for v outside a proper Zariski-closed subset of T, some G ∈ N has G(v) ≠ 0, and for
every such G, conditions (1)–(3) of Criterion 32.3 hold. So the frame carries a successful flag **(proven)**.

*Proof.* If every member vanished on T, which has dimension 9, each would have rank ≤ 6, contradicting (ii). So
G(v) ≠ 0 for some G off a hypersurface. A failure of (1) or (2) gives a dependency among G_P, H₁_P, H₂_P, H₁_v, H₂_v.
Since G_P, H₁_P, H₂_P are independent by (i), some nonzero K ∈ N has K_v ∈ N_P, the 3-dimensional span of the
gradients. In I = {([K], v) : v ∈ T, K_v ∈ N_P}, the fiber over [K] lies in K⁻¹(N_P), of dimension ≤ 15 − rank K.
That gives ≤ 6 + 2 for rank ≥ 9, ≤ 7 + 0 for the finitely many rank-8 points, and nothing else by (ii). So
dim I ≤ 8 < 9 = dim T, and generic v avoids its image. If (3) fails, some nonzero K ∈ N_v has S totally isotropic.
With dim S = 8 this needs 12 − rank K + rank K/2 ≥ 8, so rank K ≤ 8, hence = 8 by (ii). Then S ⊇ ker K, because
S + ker K is isotropic. So every K′ ∈ N_v has K′_P|ker K = 0. N_v is 2-dimensional and contains K, so this puts a
K′ ∉ ⟨K⟩ in the kernel of the map in (b), a contradiction. ∎

If every member has rank ≥ 9, (ii)–(iii) are empty. Compared with (R) at r = 3 (rank ≤ 7 empty, rank ≤ 8 finite,
rank ≤ 9 at most a curve), Lemma 32.4 drops the curve condition and adds (b), so neither implies the other.
*Correction to my working notes:* I first wrote that uniform rank ≥ 9 is weaker than (R). It is not comparable,
because (R) allows finitely many rank-8 members.

*Block form.* At aligned frames N splits as F^q ⊕ F^u (no q–u coupling in any sampled frame). Then rank is
additive, and (ii) says that the multiplicity of the eigenvalue n(b+c) − a of bW_D + cW_A (4 × 4) plus that of a in
bZ_D + cZ_A (8 × 8) never reaches 5.

*Evidence at random aligned frames (experimental: F_p-rational points of P(N) only, p = 31 or 23).* Every sampled
frame satisfied (i), had minimum rank ≥ 8, and satisfied (b) at every rank-8 point, and Criterion 32.3 passed at all
420 random roots. The minimum rank over the net was:

| order | frames | min rank 11 | 10 | 9 | 8 |
|---|---|---|---|---|---|
| 12 | 60 | 11 | 47 | 1 | 1 |
| 20 | 30 | 5 | 25 | 0 | 0 |
| 28 | 15 | 7 | 7 | 1 | 0 |

Log: `logs/A30/netstruct_aligned.log`.

*Not every aligned frame works (verified).* I sampled 200 of the 126,784 labelings whose identity frame the exhaustive
run had to replace (four seeds, 50 each, from the final fallback files). At the identity frame, 195 have gradient rank 2,
so (i) fails; their minimum net rank ranges from 2 to 10. The other 5 have gradient rank 3 but still fail. Four of them
have a rank-2 member, and (1) fails at every sampled root. One has a rank-4 member, and (2) fails. One explicit case is
(σ₁, Π = [2,0,4,7,1,6,5,11,3,9,10,8]). There W_D = W_A = 4I₄ exactly, so the pencil ⟨8F₀ + F_D, 8F₀ + F_A⟩ kills
the q-block and contains a rank-2 member. Condition (1) fails at all 40 sampled roots, and the full tester fails at
'rank4' every time. The same labeling passes at three random aligned frames. Logs: `logs/A30/identity_frame_fallbacks.log`,
`logs/A30/counterex.log`.

*What remains open.* Independence of the restricted quadrics is not a property of every aligned frame, so a universal
proof has to choose the frame. The natural target is that every regular labeling has an aligned frame satisfying
(i)–(iii). One way would be to show that scalar quaternion Gram blocks and the eigenvalue coincidences behind (ii)
cut out a proper subset of the frames. **Open** for orders ≥ 20. At order 12 the question is settled by §6.

## 8. Status

- Condition (R) at r = 3 and "the ascent needs only a flag": **checked against the manuscript**, as San stated.
- Explicit degree-8 curve for omission 85: **verified** (two independent checks); linear floor 9.86e-7 along it.
- Exact speed for a prescribed derivative (Codex's correction): **verified**; my a₀, a₁ equal Codex's (§4a).
- Modular-to-rational lift: **proven** (Lemma 32.1); unit pivot minors at every chart of San's script **verified**.
- One flag per regular labeling suffices: **proven** (Proposition 32.2, with note 31 Corollary 31.3).
- San's three-condition criterion: **proven** (Criterion 32.3), and it agrees with a child search on samples.
- Lemma 32.4 (hypotheses (i)–(iii) at a frame give independence of the restricted quadrics for generic v): **proven**.
- Not every aligned frame satisfies them: **verified** (explicit order-12 identity frame).
- Order 12: every labeling is regular, and each has a flag in at least one component: **verified by exhaustion** (§6),
  0 singular inputs and 0 failures in 5 × 12! pairs. Depends on the audited note 30 reduction. Both components: not claimed.
- Orders ≥ 20: flag existence at every regular labeling **open**. It reduces to the existence, for each labeling, of an
  aligned frame satisfying (i)–(iii) of §7. All sampled random aligned frames do (experimental).
- Pencil route of note 31: kept as an alternative, unchanged. Singular labelings: not started, as instructed.

## 9. Post-audit corrections (Codex, 88472ba; incorporated 13 Dec, phase 6ab)

This section supersedes the conflicting sentences above, which are kept for the record. Details in note 33 §1.
- The census here establishes a flag in at least one component per order-12 labeling. Codex's independent census
  established both components; the order-12 theorem now holds in both, subject to the audited note 30 reduction.
- Lemma 32.4 strengthens to Lemma 33.1 (ranks 7 and 8 admitted under (b), no finiteness).
- Under (b), the full preimage κ_K⁻¹(N_P) has dimension 13 − r; the incidence fibre inside T has dimension 11 − r.
- §7's comparison with (R) is wrong for this family: F₀ is invertible, so the original hypotheses of Lemma 32.4 imply (R).
- "All 150,783 written certificates were re-verified": the source commit holds 12,000 original rows, which Codex
  authenticated; Codex regenerated and verified fresh flags at all 150,783 positions. The other 138,783 original rows
  were checked by me at run time and are in the project files only.
- Item 118's uniform description ("scalar quaternion blocks and condition (1) failing") is not uniform: one of the five
  extra cases has non-scalar blocks and one fails (2). The §7 prose already separated the (2) case.
