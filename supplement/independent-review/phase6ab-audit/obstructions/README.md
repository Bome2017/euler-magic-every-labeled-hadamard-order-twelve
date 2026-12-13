# Exact identity-frame classification • item 124

**Result.** The independent rational calculation accounts for all 126,784 frozen identity-frame exceptions. It also decides the geometric dimension question in every full-gradient case. In particular, all 1,552 compressed cases for which the original finite-field test did not certify finiteness genuinely have a line in $X_8$. That conclusion uses a separate characteristic-zero proof. A failed modular test alone would not justify it.

## Scope and reproduction

The only labels processed are those in the [fixed exception file](../inputs/previous/exceptions.txt.xz) from 88472ba (private research repository, commit `88472ba`, `phase6aa-audit/census/exceptions.txt.xz`). No enumeration of other inputs is involved. This check establishes the status of each listed pair. Completeness of that list among all reduced order-12 inputs remains the result of the earlier audit.

From the audit root run

~~~sh
set -euo pipefail
python3 -I -B obstructions/classify.py | diff -u obstructions/classify.log -
~~~

The [checker](classify.py) uses CPython, NumPy and SymPy, tested with versions 3.13.2, 2.3.1 and 1.14.0 respectively. It imports no earlier classification or certificate code. The [log](classify.log) records counts, including the exact compression coefficients. The checker also reconstructs and compares the [index](index.txt) byte for byte. Each index line has seventeen decimal fields, in order the zero-based involution index, twelve column images, multiplicity, compression bit, rank of the compressing member (zero for none), and finiteness bit for $X_8$. One line represents one *identical ordered triple of forms*, without taking any group quotient.

## Data and full-gradient test

The program pins the compressed and uncompressed exception digests, the [Paley representative](../inputs/scripts/A28/h12.txt) and the [five involutions](../inputs/scripts/A28/sig.txt). It confirms distinct records, valid permutation images, $HH^t=12I$, and the sign and involution conditions. For each record let $X_{ij}=H_{i,\pi(j)}$. Let $L_b$ be the twelve coefficient matrices for quaternion and octonion left multiplication on their respective blocks, defined by recursive doubling
\[
 (a,b)(c,d)=(ac-\bar d b,\ da+b\bar c).
\]
The two active blocks have sizes four and eight. The checker tests all basis norm-composition identities and $L_0+L_4=I$. Write $E=\operatorname{diag}(I_4,0_8)$, $G=2E-I$, and $P=e_0+e_4$. For mark $J$ equal to the identity or $\sigma$ the design matrix has entries $(L_bH)_{i,\pi(Ji)}$ in position $(i,b)$. Its Gram matrix minus $12E$ gives $D$ or $A$. Thus the triple is $(G,D,A)$.

At $P$ the three polar rows are $GP,DP,AP$, viewed as columns. The last two have coordinates $(-8,8)$ at indices $(0,4)$, so adding $8GP$ to each clears those entries. Their new columns $d,a$ are perpendicular to the nonzero $GP$. The exact gradient rank equals
\[
 1+\mathbf 1_{\|d\|^2+\|a\|^2>0}
  +\mathbf 1_{\|d\|^2\|a\|^2-(d^ta)^2>0}.
\]
All these computations use integer arrays. The design entries are zero or signs, all form entries have magnitude at most eight, and each transformed column has at most ten entries of magnitude at most eight. The Gram products have magnitude at most $640^2$, safely inside signed 64-bit arithmetic. For full-rank records exact bytes of both full matrices, after range checking, are used to group equal triples. Subsequent computations use exact symbolic integers and rationals.

| Involution | Rank one | Rank two | Rank three |
|---:|---:|---:|---:|
| 0 | 88 | 54,808 | 904 |
| 1 | 0 | 16,192 | 456 |
| 2 | 24 | 15,880 | 64 |
| 3 | 32 | 21,312 | 1,048 |
| 4 | 0 | 15,976 | 0 |
| Total | 144 | 124,168 | 2,472 |

## Compression and the geometric rank locus

Let $B$ have columns a rational basis of $T$, computed as the common kernel of the three polar rows. The checker takes the kernel of the matrix formed by vectorizing $B^tGB,B^tDB,B^tAB$ into three columns. This tests linear dependence on the full tangent. The rank is unchanged by extending the field. Every nontrivial kernel here is one-dimensional. Its primitive relation yields a nonzero $K$ whose exact rank is computed and whose compression is checked directly.

To settle the dimension of $X_8$ use the following two **different** projective lines. All forms at this stage have independent differentials, hence are independent in the net. The parameter plane contains $[G]$ outside $X_8$.

1. Consider the line $aG+b(D+43A)$. The point $b=0$ has full rank. If $b\ne0$ and a member has corank at least four, multiplication by $G=G^{-1}$ shows that $G(D+43A)$ has an eigenvalue $-a/b$ with eigenspace dimension at least four, hence algebraic multiplicity at least four. Compute the characteristic polynomial $h$ over $\mathbb Q$ and iterate $h\leftarrow\gcd(h,h')$ three times. In characteristic zero each step lowers each positive root multiplicity by one, even over the algebraic closure. A constant result proves the line disjoint from $X_8$. Every projective plane curve over the algebraic closure meets every projective line, so $X_8$ is finite. This is a sufficient line test and does not assume diagonalizability.
2. For every case still undecided set $M=D+8G$, $N=A+8G$. At the ten projective points $(0:1)$ and $(1:j)$ for $0\le j\le8$, compute exact ranks of $bM+cN$. The maximum $r$ in each case is at most eight. Every minor of size $r+1$ is homogeneous of degree $r+1\le9$, so ten distinct projective zeros force it to vanish identically. The entire line belongs to $X_8$ and its generic rank is exactly $r$. This supplies a positive-dimensional component, since the ambient plane is not wholly in $X_8$.

| Full-gradient result | Distinct triples | Rows |
|---|---:|---:|
| Compressed, $X_8$ finite | 412 | 904 |
| Compressed, $X_8$ contains the line | 194 | 1,552 |
| Uncompressed, $X_8$ finite | 0 | 0 |
| Uncompressed, $X_8$ contains the line | 2 | 16 |

The 2,456 compressed inputs split into 1,864 with a rank-two relation and 592 with a rank-four relation. In the final sixteen cases the line has generic rank **four** and maximum rank four everywhere on it. None of these dimension conclusions uses the original randomized line projections or a modular heuristic.

## Why the rows are obstructed

With deficient gradients there is no regular full flag at this frame. In a compressed triple every admissible $v\in T$ has $K(v)=0$ for the nonzero compressing $K$, with $K_v\in N_P$ by polarization. Then $K\in N_v$ and the augmented five rows are dependent, so condition (1) or (2) fails.

For each remaining triple, the two-dimensional space $\langle M,N\rangle$ of rank-at-most-four members meets the two-dimensional space $N_v$ in a nonzero $K$. If (1) holds, $K_P,K_v$ are independent. Modulo the radical of $K$, the images of $P,v$ span an isotropic two-plane by $K(P)=K(v)=B_K(P,v)=0$. Its nondegenerate ambient quotient must have dimension four, and this plane equals its orthogonal complement. By the definition of $S$, its image in that quotient lies in the plane. Thus $K|_S=0$, contradicting condition (3). This last argument depends specifically on the low-rank pencil. The conclusion concerns regular full flags at the identity frame only.
