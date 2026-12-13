# Item 145 · Proposition 36.5 and the archived witnesses

**Pass, with a shorter proof recommended.** Each of the 15 recorded failing placements satisfies the full line hypothesis in characteristic zero. The exact point witnesses pass too. The [checker](check.py) also verifies the 16 fixed identity obstructions and the separate [recovered placement](../inputs/previous/unresolved.json). It only reads archived data.

## All-root proof for Appendix A

Interpret the line as a projective line of members of the original net with the indicated block properties. In the noncompressed case the restriction map identifies these members with their restrictions. If working without noncompression, specify this lift in the hypothesis, or invoke the earlier failure result for compression separately.

All members of the line have rank at most four. Indeed, the quaternion block is zero, and generic octonion rank four implies every five-minor vanishes identically on the line. For any admissible root $v$, choose any nonzero $K$ in the intersection of the two vector planes defining the line and $N_v$. This is possible even if those planes coincide. We have
\[
 K(P)=0,\qquad B_K(P,v)=0,\qquad K(v)=0
\]
by the common zero, tangency and membership in $N_v$, respectively.

If test (1) fails we are done. Otherwise its four polar rows are independent. Expressing $K$ in the basis $H_1,H_2$ of $N_v$ shows that $K_P,K_v$ are independent as well, since they use the same nonzero coefficient pair on the two disjoint pairs of rows. In the quotient by the radical of $K$, the images of $P,v$ therefore span a totally isotropic two-plane $I$. In a nondegenerate space of dimension $r$ one has $\dim I^\perp=r-2$ and $I\subseteq I^\perp$, forcing $r\ge4$. Thus $r=4$ and $I^\perp=I$. The image of $S$ lies in this plane, since both polar rows vanish on $S$. It follows that $K|_S=0$, a nontrivial dependence of the two child restrictions. Test (3) fails.

This proves failure at every admissible root at that frame. It does not infer failure from unsuccessful sampled roots, and does not obstruct other frames at the same labeling. The proof uses precisely the quotient argument of the manuscript's obstruction theorem. The witness clause of Proposition A5 can be retained as a verified example without relying on it to prove the implication.

**Openness qualification.** For a fixed basis $D,A$ of the line, on the open set $(D(v),A(v))\ne(0,0)$ the intersection is represented by $K=A(v)D-D(v)A$. The two rank tests are open on this domain by minors and the global rank upper bound. A valid witness there suffices for the density argument, provided the earlier openness of success is invoked. For a point with both evaluations zero this formula gives zero and the intersection has no unique projective member. An unspecified choice at that point alone does not justify the same openness inference. Every inspected witness is in the good domain. The direct proof above avoids this issue completely.

## Computational evidence and checks

The [archived log](../inputs/logs/A35/witness_all.log) summarizes 15 placements on ten distinct exception rows, all in involution class index 2. The matrices are reconstructed from the recorded permutations, conjugators and the frozen representative. Each labeling is matched against its zero-based row in the existing exception file. Signature and orthogonality checks use integers. Signed basis products use oriented multiplication triples independently of the original recursive implementation. The checker verifies that the 15 placements are distinct and that the earlier seed-51 placement at row 73493 is separate, including from the seed-21 placement at that same row. No seed replay is needed.

Put $G=F_0$, $D=F_D+8G$, $A=F_A+8G$ and $h=a-8(b+c)$. Thus a member is $hG+bD+cA$. At every checked frame the quaternion blocks and cross blocks of $D,A$ vanish, and the full polar matrix has rank three. The three restricted forms are independent. The restricted norm has rank eight and the earlier evaluation at original coefficients $(3,-7,11)$ has rank eight. These give the claimed generic rank since $P$ lies in the restricted radical.

* **Line rank.** On $h=0$ the full rank is exactly four and the restricted rank exactly two at **every geometric point** checked by the following polynomial argument. To prove an upper bound $k$, the checker evaluates ranks at $k+2$ distinct parameters $[1:t]$. All $(k+1)$-minors have degree at most $k+1$ and hence vanish identically. For the lower bound, a subset of principal $k$-minors in that chart has a nonzero constant gcd over $\mathbb Q$. The point at infinity is checked separately. This certifies the whole line over the algebraic closure.
* **Restricted rank loci.** In the quotient by $P$, the last three quaternion coordinate directions give a block $hI_3$. Its complement is a five-dimensional octonion subspace $W$, with the unit coordinate zero, on which the norm block has rank five. The checker verifies this splitting. On $W$, the $bD+cA$ term has rank at most two, so off the line the five-block has rank at least three. Thus the full restriction has rank at least six there. In particular $R_2$ is exactly the line. Also $X_8$ is precisely this line. Off it the quaternion rank is four, and octonion nullity four or higher would require the traceless rank-at-most-four octonion part of $bD+cA$ to have a nonzero eigenvalue $h$ with multiplicity at least four. This would give trace $4h\ne0$. Consequently $\mathcal B$ is this line too.
* **Gcd interpretation.** For these frames the actual common factors of all restricted three- and five-minors are respectively $h$ and $h^3$, up to nonzero rational units. The rank-two line bound gives those divisibilities by determinant multilinearity in $h$. There are no additional irreducible factors since rank is at least six off the line. A two-minor of the five-block nonzero on the line, extended by one or three quaternion coordinates, attains the claimed powers. This supplies the extra argument needed beyond a projected gcd with a nonconstant factor. In particular, the factor $2h$ recorded for identity row 78021 differs from $h$ by a unit only.
* **Point witness.** For reproducibility the checker takes the same fixed free coordinates $(2,3,2,2,3,4,-2,-3,3)$ in the rational nullspace basis as the source script. It checks all tangent equations and computes $(b,c)=(A(v),-D(v))\ne(0,0)$, then verifies precisely $K(v)=0$, the zero quaternion block, rank four, rank two of $[K_u e,K_u v_u]$, and the zero $2\times2$ isotropy Gram matrix. The [record](check.log) lists every vector and coefficient pair. The arithmetic checks use rational equalities, avoiding the integer truncation in the source's printed isotropy fields. The source's point test alone would not prove the global rank upper bound. Its script comment should reference Proposition 36.5 rather than 36.6.

Run from the private audit root with Python and SymPy.

~~~sh
set -euo pipefail
python3 -I -B witnesses/check.py | diff -u witnesses/check.log -
~~~
