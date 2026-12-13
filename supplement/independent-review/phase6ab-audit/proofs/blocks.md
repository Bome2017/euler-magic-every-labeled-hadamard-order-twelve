# Item 125 · Block criteria and the scalar line

[Source §4](../inputs/notes/33_root_reduction_and_frame_classification.md) · [Incidence argument](root.md) · [Exact scalar replay](../certificates/isolated.log)

Use geometric ranks over $\overline{\mathbb Q}$ and a rational signed-permutation frame. Dimensions of linear spaces below are vector dimensions unless projectivized. The number $n$ of Hadamard rows may vary. The variables are always four quaternion and eight octonion coordinates. Each output row at these frames sees precisely one of those two blocks, so a sum of marked squares has no cross term. The quaternion Gram blocks have diagonal 4 and the octonion Gram blocks have diagonal $n-4$. Each active design coefficient is a sign, from the corresponding signed basis multiplication. Throughout $P=(e_0,e_0)$ in block coordinates.

## Proposition 33.4

Read (F3) as
\[
 \operatorname{rank}(-aI_8+b Z_D+c Z_A)\ge7
       \quad\text{for every }[a:b:c]\in\mathbb P^2.
\]
That includes injectivity of the octonion projection. This is the projective net interpretation, and exactly the requirement that the positive test in blockcrit.py certifies.

(F2) makes the quaternion projection an isomorphism onto a three-dimensional space containing $I_4$. It has at most two projective rank-one points. Indeed, three linearly independent rank-one matrices would span this space, whose sum of column spaces would then have dimension at most three. This contradicts the presence of $I_4$. And the line through two different rank-one symmetric points contains no third one. After rescaling, its elements are $[u\ v]\operatorname{diag}(s,t)[u\ v]^t$ with $u,v$ independent. The outside factors are injective and surjective respectively, giving rank two when $st\ne0$. This also proves finiteness without any smoothness assertion about a plane section.

Now $X_8$ requires quaternion rank at most one by (F3). Thus $X_8$ is finite. The total rank is always at least seven. A member compressing the nine-dimensional tangent would have rank at most six by the isotropic bound. With (F1), Theorem 33.2 applies.

* If the quaternion projection has image dimension two, write the image as $\langle I,W\rangle$. Its projective kernel in the parameter plane is one point. Any nonzero image of rank at most one has a projective line of preimages after taking closure, and exists exactly when $W$ has an eigenspace of dimension at least three. When both quaternion blocks are scalar the projective kernel itself is a line. This proves the proposed weakening of (F2).
* There is a distinct weakening of (F3). If $\{\operatorname{rank}K_u\le6\}$ is finite, then $X_8$ is contained in its union with $\{\operatorname{rank}K_q\le1\}$. Under (F2) both sets are finite. **Check noncompression separately** and then use Theorem 33.2. This is the second branch of blockcheck. The source tallies pool the two branches.
* Wording matters if “nonzero member” excludes zero outputs of a projection with a kernel. In general split nets this weaker reading is insufficient. Take $F_0$ as usual, $D=2q_0q_1$, $A=2q_0q_2+u^tWu$, where $W$ has ones just above and below its diagonal and is otherwise zero. At $P$ all three vanish and the polar rows are independent. The quaternion blocks are independent. Every eigenspace of $W$ has dimension at most one by the row recurrence starting at the first coordinate. Thus every nonzero matrix in the octonion image has rank at least seven, yet $D_u=0$ and $D|_T=0$ since $q_1|_T=0$. This illustrates the needed precision in the statement. It makes no claim that these artificial forms arise from a Hadamard labeling.

## Corollary 33.5

**The conclusion holds. The asserted inclusion fails and the specialization argument needs repair.** For scalar $W_D,W_A$ write $K_q=\mu(K) I_4$ with $\mu=a-(n-4)(b+c)$ and $L_0=\ker\mu$. In this case if $K_u=0$ then $K(P)=0$ forces $\mu=0$, so $K=0$ and (F1) forces all coefficients zero. Thus the ambiguity about (F3) disappears. Away from the line the total rank is at least eleven by (F3). On the line it is seven or eight. There is no compression and $X_8=\mathbb P(L_0)$.

For any nonzero $K\in L_0$,
\[
  \ker K=Q_4\oplus\ker K_u,\qquad
  \Lambda_K=\{K'\in L_0:(K'_u e_0)^t z=0\ \text{for all }z\in\ker K_u\}.
\]
Indeed the quaternion part of $K'_P$ is $\mu(K')e_0^t$. Hence
\[
                  \langle K\rangle\subseteq\Lambda_K\subseteq L_0.
\]
At rank eight equality on the right is automatic. At rank seven the extra condition may be nontrivial. If it is, $\Lambda_K=\langle K\rangle$ and condition (b) holds. Otherwise $\Lambda_K=L_0$. Its two given restricted quadrics of rank at least three are geometrically irreducible, since a product of linear forms has rank at most two. Being nonproportional they have no common factor. They cut codimension two in $\mathbb P^7$ by the hypersurface dimension bound and the absence of a shared divisor. **Either case is sufficient for Theorem 33.3**, without a sampled rank or any assertion about generic equality.

### Does generic augmented rank nine follow?

Yes, even without the base-locus hypothesis. The following additional argument uses symmetry, the size eight, and the geometric condition (F3) on the entire line. Write $U=sX+tY$ for the octonion pencil on $L_0$. If $\det U$ were identically zero, $U$ would have constant rank seven on $\mathbb P^1$. Then $\operatorname{adj}(U)$ would be symmetric of rank one everywhere, with entries homogeneous of degree seven and no common projective zero.

Over $\overline{\mathbb Q}[s,t]$ divide a nonzero column by its homogeneous gcd, obtaining a primitive vector $z$ of homogeneous degree $d$. Over the fraction field symmetry and rank one give $\operatorname{adj}(U)=hzz^t$. A reduced denominator of $h$ divides every product $z_i z_j$, in particular all the squares. Primitivity makes it a unit. Consequently $h$ is a nonzero homogeneous polynomial of degree $7-2d$. A positive degree would give a geometric projective zero of the entire adjugate, and degree zero is impossible by parity. This contradiction proves generic rank eight.

Write $B$ for the three columns of polar rows at $P$. Generically the columns of $K$ fill the octonion subspace, while those of $B$ project onto precisely one quaternion direction. Thus $\operatorname{rank}[K\mid B]=9$ and $\dim\Lambda_K=8+3-9=2$ generically. The augmented rank is always at most nine on the line. A single rank-eight specialization already suffices to prove generic rank eight. A rank-seven sample alone does not permit an upper-bound inference about the difference $\operatorname{rank}K+3-\operatorname{rank}[K\mid B]$ from semicontinuity of the augmented rank alone. The parity argument resolves the issue under the actual hypotheses.

### Archived counterexamples to the inclusion

[Five fixed inputs](../certificates/scalar_inputs.json) come from the order-12 scalar control, in encounter order indexed from zero. The [independent checker](../certificates/scalar.py) rebuilds both multiplication tables and the marked forms over the integers, computes the rational tangent and uses $D=F_D+8F_0,\ A=F_A+8F_0$ as the basis of $L_0$. Let $X=D_u,\ Y=A_u$. Every fixture passes (F1) and has two independent restricted forms of ranks five and five. Here “rank” for the last two forms is unchanged on quotienting by $P$, a radical vector.

For fixtures 1, 2 and 4, the 36 independent positions of the symmetric cofactor array of $-aI+bX+cY$ provide 36 degree-seven polynomials. Direct expansion gives coefficient determinants $767720,267598,674599$ modulo $1000003$, respectively. Hence these minors span all ternary septics over characteristic zero, proving (F3). For each fixture $\det(X+tY)$ has degree eight with eight distinct roots. At such a root $Y e_0$ is in the image precisely when every determinant replacing one column by $Y e_0$ vanishes, by rank seven. The joint gcd of the determinant and the eight replacements is one over $\mathbb Q$. Consequently **each of the eight geometric rank-seven points of each pencil has $\dim\Lambda_K=1$**, even though $\Lambda_K=L_0$ generically. These are failures of the claimed inclusion within the very family of the corollary.

In fixtures 0 and 3 the cofactor span test was inconclusive. Exact rank-six witnesses are $X+8I$ in fixture 0 and $Y-4\sqrt{2}\,I$ in fixture 3. Thus both really do fail geometric (F3). Neither failure rules out a direct successful flag.
