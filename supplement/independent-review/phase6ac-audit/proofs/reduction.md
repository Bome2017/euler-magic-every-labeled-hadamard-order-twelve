# Items 127–130 · Reduction to an octonion rank locus

**Verdict.** Theorem 34.1 and Corollaries 34.2–34.3 hold in the signed-permutation setting. Step 7 needs a distinction about the octonion unit. The old scalar criterion's rank test follows for **generic** basis elements. The note's separate remark on weakening finiteness also needs a qualification. These points do not change the sufficient conditions.

Work over $\mathbb Q$ for the frame and over its algebraic closure for varieties, components, ranks at geometric points and codimensions. Write $P=(p,e)$ for the first unit vector in each block. Use the polar row $K_P=(\phi(K)p,\psi(K)e)^t$ with the blocks viewed as symmetric maps. The derivative is twice this row. Every member vanishes at $P$. By (F1) the net $N$ has dimension three, the row map at $P$ is injective and the tangent $T$ has dimension nine. By (NC) the restriction of $N$ to $T$ is injective, and remains so after field extension by the minor criterion. The invertible norm form $F_0=I_4\oplus(-I_8)$ makes $X_8$ proper in the parameter plane. The locus $R^u_6$ is taken in that same plane, including all projective points of $\ker\psi$.

We use the accepted Theorem 33.3 argument (private research repository, commit `ccf8fc9`, `phase6ab-audit/proofs/root.md`). Under (F1) and (NC) the remaining tests are at the generic point of each geometric curve component of $X_8$. Isolated points and finitely many exceptional parameters on a component are already covered by that argument.

## 127 · Which lines can occur?

Let $\Gamma$ be such a component. Under (F3w), away from finitely many points the octonion block has rank at least seven. Since the total rank is at most eight, $\operatorname{rank}\phi(K)\le1$ on this open and hence on all of $\Gamma$ by the two-minors.

A symmetric rank-one matrix with constant diagonal $\delta$ has $\delta\ne0$. Otherwise the principal two-minors force every off-diagonal entry to square to zero. With $s_i=M_{i0}/\delta$ the two-minors give $M_{ij}=\delta s_i s_j$ and $s_i^2=1$ for every $i$. The normalized first sign is $1$, so exactly eight projective sign classes are possible. Conversely each such sign matrix has rank one and constant diagonal.

For each class write $E_s=\phi^{-1}(\langle ss^t\rangle)$, the vector space denoted by $\Lambda_s$ in the note. The locus $\operatorname{rank}\phi\le1$ is the union of their projectivizations, allowing empty ones. None contains $F_0$, so $\dim E_s\le2$. Irreducibility and dimension force $\Gamma=\mathbb P(E_s)$ for some two-dimensional $E_s$. Distinct classes have preimages intersecting exactly in $\ker\phi$. A line carrying any nonzero quaternion block therefore cannot mix classes. If the same line occurs twice it is the projectivized kernel, on which every quaternion block is zero.

* If $\dim\ker\phi=0$, there are no such lines.
* If $\dim\ker\phi=1$, any candidate line carries a unique class off its single kernel point. In fact at most one sign class can occur in the two-dimensional image of $\phi$, since two distinct rank-one points would span that image and every combination would have rank at most two, excluding $I_4$. To lie in $X_8$ the octonion determinant must vanish identically along this candidate line. Its generic octonion rank is then seven and total rank eight.
* If $\dim\ker\phi=2$, the image is the scalar direction. The line $\mathbb P(\ker\phi)$ is contained in $X_8$ and has generic rank seven or eight. A larger kernel is impossible.

The common quaternion kernel on the line is $Q_0=s^\perp$ in the nonscalar case and the whole four-space in the scalar case. At an exceptional point the individual kernel can be larger.

## 128 · The direction of inclusion

Set $E=E_s$ for the given line. Every $K'$ has a unique expression $H+tF_0$ with $H\in E$. For every nonzero $K\in E$, the subspace $Q_0\oplus0$ lies in $\ker K$. On this subspace $K'_P$ acts by $t\,p^t q$. In the nonscalar case, with $s_0=1$, take $q=p-s_1 e_1$ in quaternion coordinates. Then $s^tq=0$ and $p^tq=1$. In the scalar case take $q=p$. Hence $K'\in\Lambda_K$ forces $t=0$. Symmetry gives $K\in\Lambda_K$. Thus
\[
 \langle K\rangle\subseteq\Lambda_K\subseteq E
\]
at every point of the line. Dimension one gives condition (b) of Theorem 33.3. Dimension two gives equality with $E$. The extra octonion kernel at a rank drop may force dimension one. The proof never discards that kernel.

## 129 · The lift and the base locus

Let
\[
 U_0=\{u:(\psi(H)e)^t u=0 \text{ for all }H\in E\},\qquad
 W=\{(q,u)\in Q_0\oplus U_0:p^tq=e^tu\}.
\]
There are at most two defining linear conditions on $U_0$. The polar equations for $E$ and $F_0$ give $W\subseteq T$. Projection $\pi:W\to U_0$ is surjective by the vector $q$ of item 128, with kernel of dimension $\dim Q_0-1$. In the nonscalar case $\dim W\ge8$ and $P\notin W$, since $s^tp\ne0$. Therefore $T=W\oplus\langle P\rangle$. In the scalar case $\dim W\ge9$ and $T=W$. In either case $\dim U_0=6$ and $W\to T/\langle P\rangle$ is onto.

Every $H\in N$ has $P$ in the radical on $T$. Write $\bar H$ for the induced form on $\bar T=T/\langle P\rangle$. For $H\in E$ and $w=(q,u)\in W$,
\[
 \bar H([w])=H(w)=\psi(H)(u).
\]
Consequently the two common zero cones on $\bar T$ and on $U_0$ have the same inverse image in $W$ under two linear surjections. A linear splitting identifies each inverse image with the corresponding cone times an affine kernel. Codimension is preserved. This argument avoids treating the projectivization of a projection with kernel as an everywhere-defined map. The cones below have positive dimension, so projectivizing preserves their codimensions.

**Step 7 qualification.** In the nonscalar case choose $H$ with $\phi(H)=\mu ss^t$, $\mu\ne0$. Then $e^t\psi(H)e=-\mu$ by $H(P)=0$, hence $e\notin U_0$. The octonion unit annihilates $U_0$ under each of the indicated pairings, but is not itself a radical vector of the restricted forms in this case. Here one can identify $\bar T$ with $W$ and project to $U_0$. In the scalar case $e\in U_0$ and it is in each restricted radical. The projection then induces $\bar T\to U_0/\langle e\rangle$. The common-cone proof works in both cases.

If $\psi(H)|_{U_0}=0$ for $H\in E$, the equality on $W$ and its surjection onto $\bar T$ force $H|_T=0$. Thus (NC) makes the restricted pencil two-dimensional. Restriction to a subspace of codimension $c$ loses at most $2c$ in rank by deleting $c$ rows and columns in adapted coordinates. The generic octonion rank is at least seven, so the generic restricted rank is at least three. Choose two independent generic members. A quadric of rank at least three cannot be a product of linear forms, even over the algebraic closure. These two independent quadrics therefore have no common irreducible divisor. Their common affine zero set has codimension at least two by unique factorization and at most two by the height bound for a proper two-generator ideal. This gives codimension two on $U_0$ and hence on $\mathbb P(\bar T)$.

These facts verify the curve hypotheses in both possibilities for $\Lambda_K$. Theorem 33.3 therefore gives a nonempty open set of successful roots, with rational points by density on the rational projective root space. No condition on independence of the quaternion blocks was used.

## 130 · Consequences and archived ranks

**Corollary 34.2.** A compressing member would send $T$ into its three-dimensional annihilator by polarization, and the three remaining domain directions add at most three to the rank. Thus $\operatorname{rank}K\le6$, implying $\operatorname{rank}\psi(K)\le6$. Emptiness of the pulled-back $R^u_6$ excludes this and implies (F3w). This proves the corollary.

**Corollary 34.3.** Scalar quaternion blocks give exactly the scalar line above. No specialization assumption is necessary. For the earlier rank-seven issue, the valid inclusion is $\Lambda_K\subseteq\ker\phi$ along that line. The earlier proof and examples (private research repository, commit `ccf8fc9`, `phase6ab-audit/proofs/blocks.md`) already distinguish the validity of the old conclusion from the failure of its proposed containment. The new conditions guarantee independence of any basis after restriction and rank at least three for **generic** members. A prescribed basis can contain an exceptional parameter in $R^u_6$.

To see the distinction solely at the level of split nets, take $F_0$ as above and $E$ generated by $0\oplus X,0\oplus Y$, where $X$ is the symmetric adjacency matrix of edges $01,23$ and $Y$ that of the path $0,7,6,5,4,3,2,1$. Both are hollow. Their polar rows at $P$ use octonion coordinates 1 and 7, so (F1) holds and $U_0$ is given by $u_1=u_7=0$. On it $X$ restricts to $2u_2u_3$ of rank two and $Y$ contains $2u_3u_4$, giving independence. The norm form is independent of these on $T$ by evaluating on a pure quaternion vector perpendicular to $p$, proving (NC). The path has simple spectrum by the eigenvector recurrence from an endpoint and real symmetry, giving (F3w) by Lemma 34.4. This illustrates the limitation of the deduction for a fixed basis. No realization by a Hadamard labeling is claimed.

The archived scalar logs (private research repository, commit `ccf8fc9`, `phase6ab-audit/inputs/logs/A32`) were read without rerunning the previous audit.

| Record | Frames passing the old scalar test | Sampled rank | Sampled $\dim\Lambda_K$ |
|---|---:|---:|---:|
| sc12.log | 3 | 8 | 2 |
| sc20_0.log | 8 | 8 | 2 |
| sc20_1.log | 5 | 8 | 2 |

All sixteen logged positive samples therefore use rank eight. A nonzero modular eight-minor certifies rank at least eight at the lifted point of the scalar line, where eight is also the upper bound. This confirms generic rank eight for each such pencil. It says nothing about absence of rank drops elsewhere. The other two order-12 scalar records lacked (F3) and were excluded from the sixteen.

## Scope of the remark after Theorem 34.1

If a curve $C$ lies in $R^u_6$, the exact condition for $C\subseteq X_8$ is that the two generic block ranks sum to at most eight. The note's quaternion cutoff of two is sufficient and is equivalent when the generic octonion rank equals six. It need not be necessary at lower generic rank. This caveat concerns the discussion outside (F3w), and does not affect the theorem.
