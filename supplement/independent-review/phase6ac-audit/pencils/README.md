# Item 132 · Exact pencil certificates

**All 440 reported negative rows are genuinely degenerate.** They represent 46 distinct ordered matrix pairs, or 23 pencils after identifying equal rational spans. Both orderings occur in every class. The result uses exact characteristic-zero tests, independently of the original three random probes.

## Reconstruction and deduplication

[exact.py](exact.py) reads the [previous index](../inputs/previous/index.txt) and [frozen exceptions](../inputs/previous/exceptions.txt.xz). It takes full-gradient membership and compression bits from the accepted note 33 audit. Those earlier claims are inputs to this audit. It does not retest the earlier obstruction theorem, enumerate permutations or generate new frames.

The checker reconstructs quaternion and octonion left multiplication by oriented triples and verifies the basis norm identities. For a recorded column permutation $\pi$ and involution $\sigma$ it uses the two design matrices with entries $(L_b H)_{i,\pi(i)}$ and $(L_b H)_{i,\pi(\sigma(i))}$. Taking their Grams and subtracting the quaternion norm term recovers the full signed matrices. Their exact bytes identify the 608 accepted triples among the 126,784 frozen rows with the original multiplicities. Their octonion principal blocks give $D=Z_D,A=Z_A$. Design entries are zero or signs. The blocks have diagonal eight and entries of absolute value at most eight.

There are 2,472 full-gradient rows and 242 distinct ordered pairs. The diagonal-eight slice of $\langle D,A\rangle$ is the affine line $D+\mathbb Q(A-D)$, since both diagonals equal eight. The difference is always nonzero here. Divide its flattened entries by their gcd and choose the sign making the first nonzero entry positive, giving a primitive vector $w$ with pivot $j$. The key $(w,w_j D-D_j w)$ identifies this line by its direction and its intersection with coordinate $j=0$ (meaning the $j$-th entry vanishes). It therefore identifies its linear span. The program additionally verifies that every class consists of just one pair and its swap, before testing its spectrum. No quotient by conjugacy or signed symmetries is taken.

The resulting **121 pencils** are indexed from zero. The [row map](rows.tsv) gives one-based line indices in the decompressed exception file and previous index, pencil ID, swap bit relative to the recorded representative, compression bit, exact discriminant status and membership in the first-400 control. The [pencil file](pencils.jsonl) gives both matrices and certificates for each representative. The [commutant file](kernels.jsonl) gives a primitive integral row basis over $\mathbb Q$ with each $8\times8$ matrix flattened in row-major order.

## Two independent discriminant calculations

1. For $M=D+tA$ the first checker computes $\gcd(f_M,f'_M)$ in characteristic zero at successive integer parameters $t=-28,\ldots,28$. A degree-zero gcd is a positive simple-spectrum witness. A zero polynomial is never a unit. All **98** nondegenerate representatives already have a simple member at $t=-28$. The other **23** have positive gcd degree at all 57 parameters. Since a nonzero polynomial in this chart has degree at most 56, the 1,311 repeated-root tests prove homogeneous discriminant vanishing identically, including the point at infinity. A swap just exchanges the projective coordinates.
2. The standalone [check.py](check.py) uses only the Python standard library. It computes the integer Gram matrix of $I,M,\dots,M^7$ for the Frobenius inner product and takes its determinant by fraction-free elimination. Real orthogonal diagonalization identifies the Gram matrix with $V^tV$ for the square Vandermonde matrix of eigenvalues. Its determinant is exactly the discriminant. The number of independent initial powers is the number of distinct eigenvalues, so the first dependent power also verifies the gcd degree. The checker recovers 1,311 zero and 98 positive discriminants.

The rebuilt ordered stream of both matrices (signed bytes) and the exact simple-spectrum bit matches both guarded source drivers under SHA-256, as recorded in [exact.log](exact.log), [negctl34.log](../certificates/negctl34.log) and [commutant.log](../certificates/commutant.log). The agreement is a check of the specific archived runs. Three modular misses would be insufficient evidence in another run.

## Commutants over characteristic zero

For each pencil solve $XD=DX$ and $XA=AX$ on all 64 unknowns. A fraction-free rational kernel computation supplies independent integer solutions. If there are $d$ such solutions then the rational dimension is at least $d$. The coefficient matrix has rank $64-d$ modulo $1{,}000{,}003$, so its rational rank is at least $64-d$ and its rational kernel dimension is at most $d$. The bounds agree in all 121 cases. The standalone checker builds the equations entry by entry, checks all matrix products over the integers, and independently verifies basis independence and rank bounds. Rational linear ranks remain unchanged over the real numbers.

Transpose preserves this commutant. Projecting by $X\mapsto X\pm X^t$ gives its symmetric and skew subspaces. These two dimensions add to $d$. The standalone checker obtains matching lower bounds for both via reduction. The skew dimension counts independent skew matrices. It is not a rank of an individual operator.

| Full dimension | Symmetric | Skew | Degenerate rows |
|---:|---:|---:|---:|
| 2 | 2 | 0 | 64 |
| 3 | 3 | 0 | 112 |
| 5 | 4 | 1 | 16 |
| 6 | 5 | 1 | 80 |
| 6 | 6 | 0 | 48 |
| 7 | 6 | 1 | 104 |
| 8 | 6 | 2 | 16 |

In each degenerate row there is a nonscalar **symmetric** commuting matrix. Its real eigenspaces supply a simultaneous orthogonal block decomposition. A nonscalar commutant alone would be insufficient by [example R](../examples/README.md). All pairs in the index are noncommuting. In the first 400 nondegenerate control rows the exact full dimensions are 1, 2, 3 and 5 with counts 273, 84, 27 and 16. Thus simultaneous reducibility by itself does not imply repeated spectrum in every direction. The complete exact reconciliation of the original commutant log also checks its single-matrix gcd-degree field.

## What repeats in these data

For the 23 degenerate pencils let $\ell=x-8(b+c)$. Over $\mathbb Q[t,x]$, with $b=1,c=t$, a second symbolic calculation checks the repeated factors of $\chi=\det(xI-D-tA)$. For 22 pencils $\gcd(\chi,\partial_x\chi)=\ell$ in this chart. In the remaining pencil, ID 24, the homogeneous identity is
\[
 \chi=\ell^4\big(x^2-16(b+c)x+16(b^2+10bc+c^2)\big)^2.
\]
The checker verifies exact multiplicity in the affine polynomial, which suffices by homogeneity. Thus $8(b+c)$ is repeated in every direction for every one of these pencils. This statement concerns the selected finite data only.

Compute the fixed eigenspace as $\ker(D-8I)\cap\ker(A-8I)$. Generic multiplicity follows from the polynomial identity and real symmetry. It is also attained at $[1:-28]$ by exact rank.

| Fixed dimension | Generic dimension | Pencils | Rows |
|---:|---:|---:|---:|
| 2 | 2 | 10 | 200 |
| 1 | 2 | 12 | 224 |
| 2 | 4 | 1 | 16 |

In 240 rows the generic repeated eigenspace has a moving part. If the whole generic eigenspace were fixed, every vector in it would satisfy the two coefficient equations separately. This is compatible with common reducibility. It is distinct from the scalar-commutant example S. The 16 uncompressed rows correspond to ID 24. There the checker also exhibits two skew operators commuting with both matrices. They have ranks six and two with disjoint supports. Their sum squares to $-I$, giving a genuine orthogonal complex structure. This evidence describes mechanisms present in the frozen inputs. It does not classify all octonion Gram pencils or all singular symmetric pencils.

## Reproduce

From the audit root run

~~~sh
set -euo pipefail
python3 -I -B pencils/check.py | diff -u pencils/check.log -
python3 -I -B pencils/exact.py | diff -u pencils/exact.log -
~~~

The first command verifies the stored matrix certificates. The second also reconstructs their connection to the frozen rows, computes the symbolic identities and compares all three data files byte for byte.
