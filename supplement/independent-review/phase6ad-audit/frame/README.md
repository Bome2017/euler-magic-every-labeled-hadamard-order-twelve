# Item 141 · The missing hunt2B frame

**Verdict.** This is an actual geometric obstruction to every regular full flag at this fixed frame. The joint locus $\mathcal B$ and the full rank-at-most-eight locus $X_8$ have the same underlying set, a projective line. Every point of that line has full-form rank four and restricted rank two. A failure of bounded sampling would not by itself prove any of this.

## Identity of the frame

The [pinned driver](../inputs/scripts/A34/hunt2B.py) prints at most ten noncompressed records. The unclassified case lies outside that printed prefix. The [source log](../inputs/logs/A34/hunt2B.log) does not encode the seed. See the [recovery record](../certificates/README.md) for the seed discrepancy and authentication.

| Field | Value |
|---|---|
| Reproducing parameters | Seed 51, M = 12 |
| Frozen exception file | Row 73493 zero-based, line 73494 one-based |
| Within-row conjugator | Slot 9 zero-based, the tenth placement |
| Index in the captured 130 | 110 zero-based |
| Column images $\pi$ | 0, 7, 4, 2, 9, 3, 5, 1, 11, 8, 10, 6 |
| Involution | Index 2, images 1, 0, 3, 2, 5, 4, 7, 6, 11, 10, 9, 8 |
| Signed basis images under $C$, one-based | −1, 2, 3, −4, −10, 12, 9, −11, −6, −8, 5, 7 |

[unresolved.json](unresolved.json) contains the original representative $H$, actual labeled matrix $X_{ij}=H_{i,\pi(j)}$, both markings (identity and the listed involution), signed permutation matrix, $P$, all three characteristic-zero matrices $F_0,F_D,F_A$, and all ten sampled modular vectors and pivot changes. Columns of $C$ are the signed basis vectors indicated above. Permutation and matrix indices otherwise start at zero. The recorded row and slot identify the recovered placement within the reproduced deterministic stream.

SHA-256 of the JSON is `ab09acf05269d71fb4728ffe7ad2380e3e70b3cd57eb6c49e19ddac44e555288`.

The [reconstruction](recover.py) uses an oriented Fano multiplication table, independently of the driver's recursive multiplication. For each of the twelve coefficient operators $L_i$, supported on quaternion or octonion coordinates, form $C L_i C^t X$. The design matrix of a marking has row $j$ equal to the twelve coefficients in the selected cell of row $j$. Its column Gram minus $12\operatorname{diag}(I_4,0_8)$ gives the marked form. The reconstruction checks both markings, signed orthogonality, the basis norm identities, the common zero, and the full integer matrices against their modular digests.

## Exact rank calculation

Use variables $(q_0,\dots,q_3,u_0,\dots,u_7)$ and $P=(e_0,e_0)$ in the two blocks. Put
\[
 G=F_0=I_4\oplus(-I_8),\quad D=F_D+8G,\quad A=F_A+8G.
\]
These are an invertible change of basis of the original net. The quaternion blocks of $D,A$ vanish. Their polar rows at $P$, together with that of $G$, are given in order $G,D,A$ by
\[
 q_0-u_0,\qquad 4(u_1-u_2+u_3),\qquad -4u_3.
\]
They are independent, and $T$ is defined by $q_0=u_0,\ u_1=u_2,\ u_3=0$.

For $K=bD+cA$, matrix multiplication in the archived coordinates gives
\[
 \frac{K(q,u)}8=
 \begin{pmatrix}u_0&u_1+u_2&u_5\end{pmatrix}
 \underbrace{\begin{pmatrix}
 b&b-c&0\\
 0&c&-b\\
 -c&0&c-b
 \end{pmatrix}}_{L}
 \begin{pmatrix}u_1-u_2\\u_3\\u_6\end{pmatrix}.
\]
The two triples comprise six independent linear coordinates. The determinant of $L$ vanishes identically, and two of its minors are $-b^2$ and $c^2$. Thus $L$ has rank exactly two everywhere on the geometric projective line. The off-diagonal symmetric form consequently has rank four. On $T$,
\[
 K/8=u_6\big(-2b u_1+(c-b)u_5\big),
\]
which has rank two for every nonzero $(b,c)$. The two restrictions are independent and the norm restriction adds the $q_1^2$ term. Hence the frame is noncompressed. Passing to $T/\langle P\rangle$ preserves rank.

In fact for the octonion block $K_u$,
\[
 \det(w I_8-K_u/4)=w^4\left(w^2-3b^2+2bc-3c^2\right)^2 .
\]
The [symbolic checker](obstruction.py) verifies this polynomial identity. At $a\ne0$, the quaternion block of $aG+K$ has rank four and the octonion block $K_u-aI$ has nullity at most two by algebraic multiplicity. Thus the full rank off the line is at least ten, including over the algebraic closure. The underlying geometric sets satisfy
\[
 \boxed{\mathcal B=X_8=\mathbb P\langle D,A\rangle}.
\]
In the original coefficients this line is $a_{\rm original}=8(b+c)$. No assertion about scheme multiplicities is needed. The unshifted octonion pencil has $8(b+c)$ as an eigenvalue of multiplicity at least four.

## Why no regular full flag can succeed

Take any admissible $v\in T$. The two-dimensional spaces $N_v$ and $\langle D,A\rangle$ inside the three-dimensional net intersect in some nonzero $K$. Fix a basis $H_1,H_2$ of $N_v$ and let $S$ be the common kernel of the four polar rows at $P,v$. If test (1) fails, success is already excluded. Otherwise $K_P,K_v$ are independent, since the four rows are independent and the same nonzero coefficient pair gives the two combinations.

Pass to the four-dimensional nondegenerate quotient by $\operatorname{rad}K$. The images of $P,v$ are independent and totally isotropic because $K(P)=K(v)=B_K(P,v)=0$. Their plane equals its orthogonal complement. Every element of $S$ pairs to zero with both $P$ and $v$ under $K$, so its image lies in that plane. Therefore $K|_S=0$. This gives a nontrivial dependence of the two child restrictions and contradicts (3).

This proof covers all admissible roots even over the algebraic closure. As a separate consistency check, all ten captured roots have rational lifts preserving the three tangent equations. Each lift has four-row rank four, augmented rank five, and child span dimension one. It is condition (3) that fails in every replayed trial. The obstruction concerns this frame and this regular flag construction only. It gives no obstruction for every conjugator at the labeling or for other rational lifting methods.
