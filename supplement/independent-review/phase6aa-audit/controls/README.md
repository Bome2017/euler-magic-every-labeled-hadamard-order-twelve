# Items 118 and 120 • exact controls

## Reproduction

From the phase6aa-audit directory use Python with assertions enabled. The checks here used CPython 3.13.2, NumPy 2.3.1 and SymPy 1.14.0. The obstruction calculation uses only the standard library.

~~~sh
set -euo pipefail
python3 -I -B controls/identity.py | diff -u controls/identity.log -
python3 -I -B controls/speed.py | diff -u controls/speed.log -
scratch=$(mktemp -d)
xz -dc census/exceptions.txt.xz > "$scratch/exceptions.txt"
python3 -I -B controls/obstruction.py "$scratch/exceptions.txt" | diff -u controls/obstruction.log -
~~~

## Item 118. Which hypotheses actually fail

Use the audited Paley representative and zero-based involution indices. The first record below is from [counterex.py](../inputs/scripts/A30/counterex.py). The next five appear in order in [identity_frame_fallbacks.log](../inputs/logs/A30/identity_frame_fallbacks.log). A permutation maps column position $j$ to the representative column $\Pi(j)$. The ambient skew marking gradients have rank two and the mixed gradients at the identity frame have rank three for **all six** records. Define $D=F_D$, $A=F_A$ and $G=F_0$. Here $W_D,W_A$ are uncorrected quaternion Gram blocks, so the actual upper blocks of $D,A$ are $W_D-12I_4,W_A-12I_4$.

| Case | $\sigma$ | $\Pi$ | $W_D=W_A$ | Member $K$ | Exact rank | Stage for the fixed rational root |
|---|---:|---|---|---|---:|---|
| 0 | 1 | 2 0 4 7 1 6 5 11 3 9 10 8 | $4I_4$ | $D-A$ | 2 | (1) |
| 1 | 0 | 2 4 7 0 1 10 5 11 6 9 8 3 | $4I_4$ | $D-A$ | 2 | (1) |
| 2 | 0 | 8 10 6 11 2 9 7 1 3 0 4 5 | $4I_4$ | $16G+D+A$ | 4 | (2) |
| 3 | 0 | 4 7 2 0 1 6 5 11 8 9 10 3 | $4I_4$ | $D-A$ | 2 | (1) |
| 4 | 1 | 2 4 7 0 5 8 9 10 1 3 11 6 | $4I_4$ | $D-A$ | 2 | (1) |
| 5 | 1 | 2 7 4 0 1 6 5 11 3 9 10 8 | $W_*$ | $D-A$ | 2 | (1) |

Here $W_*=4\left(\begin{smallmatrix}I_2&-I_2\\-I_2&I_2\end{smallmatrix}\right)$. Thus the two handoff descriptions, scalar quaternion blocks and condition (1) failing, cannot both be imposed uniformly across the five additional cases. The prose in note 32 §7 already distinguishes the condition-(2) failure. All six admit an exact obstruction that does not depend on the sampled roots.

Let $P=e_0+e_4$, $N=\langle G,D,A\rangle$, $N_P=\{M_P:M\in N\}$ with $M_P=B_M(P,-)$, and $T=\ker N_P$. The [identity checker](identity.py) computes the three forms from the seven oriented multiplication triples using integer matrices. It checks the identities
\[
 K|_T=0,\qquad K(T)\subseteq N_P
\]
for each indicated $K$. Here the first is the restriction of the quadratic form and the second refers to the polar map $v\mapsto K_v$. They are equivalent by polarization. Given any root $v\in T$ with nonzero evaluation on $N$, one has $K(v)=0$. Thus $K\in N_v$. Writing $H_1,H_2$ for a basis of $N_v$, the four rows of $T_1=[(H_1)_P;(H_2)_P;(H_1)_v;(H_2)_v]$ together with the pivot polar row have rank at most four. Indeed, $K_v$ is a nontrivial combination of the last two rows lying in $N_P$. This forces failure of condition (1) or (2) of Criterion 32.3.

For rank two the obstruction is stronger. The image of $P$ in the nondegenerate two-dimensional quotient by $\ker K$ is a nonzero isotropic vector, since $K_P\ne0$. Its perpendicular line is its span. Every $v\in T$ therefore gives $K_v$ proportional to $K_P$, so the four rows of $T_1$ alone are dependent. This proves failure of (1) for every admissible root in cases 0, 1, 3, 4 and 5.

In case 2 the rational tangent
\[
 v=(4,1,2,3,4,0,5,6,10,7,8,9)^t,\qquad G(v)=-341
\]
gives $\operatorname{rank} T_1=4$ and $\operatorname{rank}[T_1;G_P]=4$. Thus condition (2) fails there, and also generically since rank four is open on the admissible root chart. The checker uses the corresponding fixed free coordinates $1,\ldots,9$ for all six rational controls. It checks the same compression obstruction over $\mathbb F_{1000003}$, including the stronger conclusion for the five rank-two examples.

**Diagnostic scope.** The [replay](identity.log) reproduces the seed-3 script's output byte for byte after relocating two paths in scratch copies. Read-only callbacks capture the signed permutations and the 40 original roots per frame. The independent Fano-line implementation and separate modular elimination check all 160 roots. All 40 identity roots fail (1). The three other archived frames, with determinants $-1,+1,-1$, pass all 40 apiece. These examples in both components concern just this one labeling. The output of the original full flag tester is reproduced separately within the same original script.

For each of the six inputs the checker recomputes all 993 projective points of each net over $\mathbb F_{31}$, every recorded rank count at most nine and the failure count for (b) at rank eight. For (b) the test is whether adjoining the three polar rows to the member increases rank by exactly two. This calculation gives a prime-field histogram. The rational results in the table come from exact matrices, without inferring characteristic-zero rank upper bounds from those histograms.

The four tallies give 195 rank-two and five rank-three gradient results among 200 **draws**. Distinctness across the four samples of 50, their precise seeds and the individual six root choices of each example are not recorded in that log. The five explicit exceptional inputs are distinct. The obstruction proves their full-flag failure without assuming the unavailable root data. No inference about all labels follows from these samples.

## Exact negative certification of the identity-frame exceptions

[obstruction.py](obstruction.py) accepts one whitespace-delimited row per input with the involution number followed by the twelve column images. It rejects malformed permutations and repeated inputs, and records the input digest. The [census ledger](obstruction.log) concerns the particular input list produced independently in this audit. Completeness and positive certificates outside the list are separate census obligations.

For each physical row and each possible source column, form the signed multiplication entries for the one active block. Each row contributes either $+1$ or $-1$ to a within-block off-diagonal Gram coordinate. Encode a positive contribution by one and a negative one by zero. Each of the 34 coordinates uses four bits, so there are no carries with four or eight addends. Recover each signed sum as twice the digit minus the block size. The diagonal coordinates of $D,A$ are fixed at $-8$ and $8$ in the two blocks, and there are no cross-block terms. This encoding preserves exact matrices, so identical pairs of codes give the same computation.

The two marking rows at $P$ each have real-coordinate portion $(-8,8)$. Subtracting the corresponding multiple of $G_P$ leaves their ten imaginary entries, read directly from the codes. The gradient rank equals one plus the rank of those two residual rows. A deficient gradient excludes a regular flag at this frame. At rank three an integer elimination computes a basis of the rational kernel $T$, and a second elimination computes the relations among the three restricted forms. A nontrivial relation gives the preceding compression obstruction. The checker verifies the full polar-image inclusion as well.

A second obstruction covers the residual inputs with independent restrictions. Put $M=8G+D$ and $N'=8G+A$. The checker verifies rank at most four at the six projective directions $(1,0),(0,1),(1,1),(1,-1),(2,1),(2,-1)$ of their pencil. Every five-row, five-column minor is homogeneous of degree five, so these six evaluations force all such minors to vanish identically. Hence the whole two-dimensional subspace of forms has rank at most four.

For any admissible root $v$, the pencil intersects the two-dimensional $N_v$ in a nonzero member $K$. If (1) holds, $K_P,K_v$ are independent. Thus $P,v$ project to independent vectors in the nondegenerate quotient by $\ker K$. They span a totally isotropic two-plane since $K(P)=K(v)=B_K(P,v)=0$. The quotient has dimension at most four, so it must have dimension four, and this plane equals its perpendicular space. Every vector of $S=\ker T_1$ pairs to zero with both $P$ and $v$ under $K$. Its projection therefore lies in that plane. It follows that $K|_S=0$, violating (3). This justifies the rejection even where the simpler compression test gives no relation.

The final input has 126,784 distinct rows. The following counts are exact over the rationals and the obstructions persist over the algebraic closure.

| Reason for rejection | Number of reduced pairs |
|---|---:|
| Gradient rank one | 144 |
| Gradient rank two | 124,168 |
| Rank-two compression obstruction $D-A$ | 1,864 |
| Rank-four compression obstruction $D-A$ | 336 |
| Rank-four compression obstruction $16G+D+A$ | 128 |
| Rank-four compression obstruction $8G+D$ | 64 |
| Rank-four compression obstruction $8G+A$ | 64 |
| Rank-at-most-four pencil obstruction | 16 |
| Total | 126,784 |

There are 608 distinct ordered form triples among the 2,472 rows with gradient rank three. Exactly 2,456 of those rows give a one-dimensional space of relations, and the remaining 16 have the low-rank pencil instead. The 124,312 gradient-deficient identity inputs and the 124,320 reported gradient-stage failures count different events. The archived algorithm breaks out immediately on a gradient failure for the current frame. At the identity frame the gradient dependence is determined by minors of two ten-entry rows with entries bounded by eight, so its rank over the rationals equals its rank at 1,000,003. Given the recorded full-run totals and exactly these exceptions, the difference of eight is attributable to gradient failures on further attempts at replacement frames.

These arguments exclude successful **regular full flags at the identity frame**. They do not exclude a different frame, a line shortcut or another rational lift.

## Item 120. Constant speed

[speed.py](speed.py) checks the exact source prefix against the previous supplied program, runs the unmodified [speed calculation](../inputs/scripts/A30/speed_check.py) and [comparison](../inputs/scripts/A30/compare_speeds.py) in a temporary directory, and verifies the archived outputs and JSON. It compares the exact speed file and the reconstructed flag and curve hashes with 77204dd (private research repository, commit `77204dd`, `first-order-audit/order12`). The earlier certificate serialization is used only to identify the outputs.

With the primitive vectors and separately cleared forms, the independent arithmetic recovers both factors by polarization from three quadratic values per pairing.
\[
 a_1=-2B_{G_1}(\hat v,\hat s)/G_1(\hat w),\qquad
 a_0=-2B_{G_0}(P,\hat w)/G_0(\hat v).
\]
The first ascent gives derivative $a_1\hat w$ at $\hat v$, so the outer residual scalar has derivative $a_1a_0$. The exact quotient rule on all twelve coordinates independently verifies $X'(0)=a_0a_1\hat v$. The [log](speed.log) confirms numerator and denominator bit lengths $(1344,1)$ for $a_0$ and $(6878,173)$ for $a_1$. Their product is a positive integer of 8,049 bits. Substitution $t/(a_0a_1)$ gives the primitive tangent. If $\hat v=cv$, the original unscaled input tangent requires $t/(c a_0a_1)$.

The same replay computes the limiting normalized gap ratio from the primitive velocity. The common speed and the overall factor two cancel in the quotient. After clearing the conjugator denominator $d$, the integer slopes used are $H_{ij}(d^2\delta Y)_{ij}-d^2\hat v_0$. The ratio is the smallest positive consecutive gap divided by twelve times the largest absolute slope. The [exact fraction](speed.log) gives approximately $9.863713506161\cdot10^{-7}$. The shorthand $2^{-20.0}$ in §2 rounds a base-two logarithm. It should not be read as an exact equality. Direct homogeneous evaluation at all three reciprocal parameters $1/(2^{8240}10^k)$, $k=2,4,6$, reproduces the archived displays, including the relatively coarse middle display. At $k=4$ the actual ratio is approximately $5.77245\cdot10^{-7}$. These finite values do not certify a lower bound throughout an interval.

**Pairing order.** The [pivots log](../inputs/logs/A30/pivots.log) prints 91 then 9 at prime 101. In [the actual print statement](../inputs/scripts/A30/mixed_polar_flag_order12.py) these correspond to $B_J(w,u)=91$ first and $B_{G_1}(v,s)=9$ second, in auxiliary-then-tangent order. Reading the prose list “s, u” in §3 as the output order would swap them. Both are units. The previous reconstruction log (private research repository, commit `77204dd`, `first-order-audit/records/rebuild.log`) independently identifies them.
