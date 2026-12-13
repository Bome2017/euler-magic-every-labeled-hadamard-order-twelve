# Audit of the root space, low-rank incidence and openness

[Note 33](../inputs/notes/33_root_reduction_and_frame_classification.md) · [Handoff](../inputs/handoff/codex_audit_phase6ab.md) · Prior flag criterion (private research repository, commit `88472ba`, `phase6aa-audit/proofs/criterion.md`)

**Verdict.** Items 121–123 and 126 pass in the stated mixed setting with the qualifications below. Theorem 33.2 gives an equivalence for finite geometric $X_8$. Theorem 33.3 gives a sufficient condition on the geometric curve components. Proposition 33.6 reduces existence to a single successful witness for **each fixed labeling and specified determinant component**. No new enumeration is used in these deductions.

## Setting and conventions

Work over $k=\mathbb Q$ with the frame and equations defined over $k$ when claiming a rational root at that frame. Take dimensions, ranks in families, components and finiteness after extension to $\bar k$. For variable frames, first ask for geometric success and then descend to a rational frame as in item 126. Denote the twelve-dimensional variable space by $V$, the three-dimensional space of quadrics by $N$, and the fixed nonzero common zero by $P$. Use the convention in the note's setting and Rational Jets,
\[
 B_K(x,y)=\tfrac12\big(K(x+y)-K(x)-K(y)\big),\quad
 K_x=\kappa_K(x)=B_K(x,-),\quad dK(x)=2K_x .
\]
In particular **$K_x(x)=K(x)$**. Note 33 §2(c) uses the factor for a derivative instead of a polar row, and §2(d) and the proof of Theorem 33.2 use $K(v)=\tfrac12 K_v(v)$. With the declared convention drop those factors of two and one half. All the affected zero equations remain correct.

Assume $K\mapsto K_P$ injective, with image $N_P$ of dimension three. Then $T=\operatorname{ann}(N_P)$ has dimension nine, contains $P$, and $\operatorname{ann}(T)=N_P$. Write $\bar T=T/kP$. For $v\in T$ the evaluation $K\mapsto K(v)$ is a linear functional on $N$. Call $v$ admissible when this functional is nonzero. Its kernel $N_v$ has a basis $H_1,H_2$. A pivot $G$ is any member outside $N_v$. Put
\[
 T_1=[(H_1)_P,(H_2)_P,(H_1)_v,(H_2)_v]_{\mathrm{rows}},
 \qquad S=\ker T_1 .
\]
Success means the three conditions of Criterion 32.3 hold. They are rank four of $T_1$, $G_P|_S\ne0$, and independence of $H_1|_S,H_2|_S$ as quadratic forms. These characterize continuation to a regular full flag. A different route to a rational lift, such as a line shortcut, is outside this failure classification.

To recall the characteristic-zero completion argument, write $f=H_1|_S$, $g=H_2|_S$. For independent restrictions $g/f$ is nonconstant and $f\,dg-g\,df$ is a nonzero polynomial one-form. Indeed, cancel a homogeneous gcd and use coprimality. A zero one-form would force each remaining factor to divide every derivative of itself, so the derivatives would vanish and both factors would be constant. Choose a rational $w\in S$ where $f$, $G_P$ and a nonzero component of this one-form are all nonzero. With coefficients frozen at $w$, the form $J=g(w)H_1-f(w)H_2$ has nonzero polar row on $S$ at $w$. Thus appending $J_w$ to $T_1$ gives rank five. This is the leaf regularity and transversality test after replacing $H_2$ by $J$ in the last pair of rows. If the restrictions were dependent, the analogous row would vanish on $S$ for every $w$. This explains the use of the three tests here.

## 121 · Root and child quotients

For $\lambda\ne0$ and $a\in k$,
\[
 K(\lambda v+aP)=\lambda^2K(v),\qquad
 K_{\lambda v+aP}=\lambda K_v+aK_P.
\]
Indeed $B_K(P,v)=K(P)=0$. Thus $N_v$, admissibility and the row space of $T_1$ are invariant under changing the representative of $[\bar v]\in\mathbb P(\bar T)=\mathbb P^7$. Changing basis in $N_v$ acts by the same invertible change on both row pairs. For $G'=\alpha G+h$ with $\alpha\ne0$ and $h\in N_v$, $h_P$ annihilates $S$, so $G'_P|_S=\alpha G_P|_S$. Hence the three tests depend only on the projective root class.

Admissibility already implies $v\notin kP$. Independently, $v\in kP$ would put the last two rows in the span of the first pair. For each $H\in N_v$ we have $H(P)=H(v)=B_H(P,v)=0$, giving $P,v\in S$. By definition of $S$, $H_P,H_v$ vanish there. Thus $\langle P,v\rangle$ lies in the radical of $H|_S$. Also $G_P$ kills both $P$ and $v$. Under condition (1), $\dim S=8$, and both the restricted quadrics and the linear functional descend to $S/\langle P,v\rangle$ of vector dimension six. Pullback from this quotient is injective, giving precisely the tests (2) and (3) on the quotient.

**Closedness qualification.** In §2(d) use successive open loci. Admissibility is open. On a chart $G(v)\ne0$ and with a local lift of the projective coordinate, take a basis $G,F_1,F_2$ and the regular formulas $H_i=F_i-F_i(v)G/G(v)$. Rank four is open there. On this rank-four locus $S$ is a kernel bundle. Its basis is regular on the charts of chosen nonzero maximal minors. Conditions (2) and (3) are open there by a nonzero entry and a nonzero two-column minor, respectively. Thus success is open in the whole root space and its complement is closed. An isolated failure predicate involving a pivot or a varying kernel is initially only relative to the appropriate chart or constant-rank locus. The proofs do not need such a predicate to be separately closed in all of $\mathbb P^7$.

## 122 · Theorem 33.2

Compression means the restriction $N\to\operatorname{Sym}^2\bar T^*$ has nonzero kernel. Since the matrix of this map is rational, the kernel is nonzero over $\bar k$ exactly when it is nonzero over $k$. By polarization, $K|_T=0$ is equivalent to $\kappa_K(T)\subseteq N_P$. If this holds for some nonzero $K$, then $K\in N_v$ for every admissible $v$. A nontrivial combination of the last two rows of $T_1$ lies in $N_P$. Hence appending $G_P$ to $T_1$ cannot give rank five and there is no successful root.

For the converse suppose there is no compression. Form the incidence
\[
 I=\{([K],[\bar v])\in\mathbb P(N)\times\mathbb P(\bar T):\kappa_K(v)\in N_P\}.
\]
It is closed since $\kappa_K(v)\bmod N_P$ is bilinear in $K,\bar v$. If $\kappa_K(v)\in N_P$ and $v\in T$, then $K(v)=0$, hence $K\in N_v$. At any admissible root, failure of (1) or (2) is equivalent to belonging to the projection of $I$. Indeed those two tests together require rank five of the augmented stack $[T_1;G_P]$, and the three $P$-rows already have rank three.

For rank $r$ let $F_K=T\cap\kappa_K^{-1}(N_P)$. The fiber over $[K]$ is $\mathbb P(F_K/kP)$, of dimension $\dim F_K-2$ including the empty case when $F_K=kP$. Since
\[
 \dim \kappa_K^{-1}(N_P)=12-r+\dim(N_P\cap\operatorname{im}\kappa_K)\le15-r,
\]
the projective fiber dimension at $r\ge9$ is at most four. Such members contribute at most $2+4=6$ dimensions. For each of the finitely many geometric parameters in $X_8$, $F_K\ne T$ by noncompression, so the fiber has dimension at most six. The projective projection of $I$ is closed of dimension at most six.

If (1) and (2) hold and (3) fails, there is a nonzero $K\in N_v$ vanishing on $S$. In the rank-$r$ nondegenerate quotient its image is totally isotropic, and is contained in its own orthogonal complement. Thus
\[
 8=\dim S\le12-r+\lfloor r/2\rfloor=12-\lceil r/2\rceil.
\]
Consequently $[K]\in X_8$. For each such point $K|_{\bar T}$ is nonzero, so its zero set in $\mathbb P^7$ is proper. Their finite union covers this failure mode. Inadmissible roots are also contained in the zero set of any fixed nonzero member restricted to $\bar T$. The complement of the resulting proper closed union is nonempty by irreducibility. Rational projective points are Zariski dense over the infinite ground field, so there is a rational successful root and hence a regular full flag.

The result requires geometric finiteness, even if some members of $X_8$ are not defined over $k$. The proof imposes no lower bound on the isolated ranks beyond the restrictions inherent in the hypotheses.

## 123 · Theorem 33.3

The mixed net contains the invertible $F_0=\operatorname{diag}(I_4,-I_8)$. Thus $X_8$ is proper in $\mathbb P^2$ and has only isolated points and curves. Retain this premise if abstracting the argument to a different system. In particular a condition only on one-dimensional **components** would not address the possibility $X_8=\mathbb P^2$.

Let $D=\ker\kappa_K$ and let $\Lambda_K$ be the kernel of $N\to D^*$ given by $K'\mapsto K'_P|_D$. Symmetry and dimensions give $\operatorname{im}\kappa_K=\operatorname{ann}(D)$. The map $K'\mapsto K'_P$ therefore identifies $\Lambda_K$ with $N_P\cap\operatorname{im}\kappa_K$. This uses injectivity at $P$. In particular $K\in\Lambda_K$.

Work separately on every geometric irreducible curve in $X_8$. On a dense open of constant rank $r$ and constant $\ell=\dim\Lambda_K$, both $D$ and $\Lambda_K$ vary as kernel bundles by fixed minors. At a generic point satisfying the hypotheses, $r\ge7$ and $\ell\le2$. Hence the full preimage has dimension $12-r+\ell\le7$, yielding projective fiber dimension at most five and contribution to $I$ at most six. The finitely many remaining points are handled by $F_K\ne T$, and ranks at least nine are handled as before.

To deal with (3), suppose $K\in N_v$ vanishes on $S$ at an admissible root passing (1) and (2). At rank seven or eight the preceding isotropic bound is attained. Thus $D\subseteq S$ since both $\dim(S\cap D)\le12-r$ and $\dim((S+D)/D)\le\lfloor r/2\rfloor$ must be equalities. For each $K'\in N_v$, the row $K'_P$ annihilates $S$, hence annihilates $D$. This proves $N_v\subseteq\Lambda_K$. If $\ell=1$ the inclusion is impossible. If $\ell=2$ it is equality, putting $[\bar v]$ in the common zero set of $\Lambda_K$.

The dimension argument for this last union needs a family, since a union over infinitely many points need not be closed. Over the above curve open, the incidence
\[
 Z=\{([K],[\bar v]):K'(\bar v)=0\ \text{for all }K'\in\Lambda_K\}
\]
is relatively closed by the two local basis equations. The projection onto the curve is projective. The assumed geometric generic fiber dimension at most five therefore holds after shrinking to a dense open by upper semicontinuity. Equivalently one may bound the dimension of components dominating the curve by one plus the generic fiber dimension and set aside the finitely many images of vertical components. The closure of the image in $\mathbb P^7$ has dimension at most six. At all removed points use the single proper quadric $K|_{\bar T}=0$, regardless of any jump in $\ell$ or change in rank. This proves the desired open-set conclusion and the stated contrapositive about unsuccessful frames.

**Scope check.** To see why properness of $X_8$ matters, consider the abstract net with $P=e_0$ on twelve variables
\[
 2x_0x_1+x_4^2,\quad 2x_0x_2+2x_4x_5,\quad 2x_0x_3+x_5^2.
\]
The gradients are independent, $T$ is given by $x_1=x_2=x_3=0$, and the restrictions are independent. Every form has rank at most four, so there are no one-dimensional components of $X_8=\mathbb P^2$. At an admissible root the two $v$-rows modulo $N_P$ are supported on the $(4,5)$ coordinates and both annihilate the nonzero pair $(v_4,v_5)$. They span at most one dimension modulo $N_P$. The augmented rank cannot be five. This example lies outside the mixed setting and explains the hidden role of its invertible norm form. It also illustrates that a failed sufficient hypothesis is not by itself a general classification of roots.

## 126 · Proposition 33.6

Fix the labeling and one determinant component $c$ of the algebraic orthogonal group. On the open $B\subset c$ of independent gradients, $T_C$ is a rank-nine kernel bundle and the constant nonzero $P$ spans a line subbundle. If $B$ is empty there is no success. Otherwise the fiberwise tests of item 121 make the successful locus open in $\mathbb P(T_C/kP)$ over $B$. The charts of the tangent bundle and the pivot choices vary regularly on the open sets where their minors or evaluations are nonzero. The frame-to-form map is polynomial.

The projective-bundle projection is open. One elementary check is to trivialize locally and use affine charts on the projective fibers. On an affine base chart a principal open in the product with affine space is specified by a polynomial in the fiber coordinates. Its geometric fiber is nonempty exactly where some coefficient is nonzero. These images are open and cover the image of any open in the bundle. Hence $W_c$, the geometric success image, is open in $B$ and therefore in $c$.

For completeness, $c$ is geometrically irreducible and its rational points are Zariski dense. Over $\bar k$, a product of at most $2n$ reflections in nonisotropic vectors realizes every orthogonal matrix for the standard dot product. Indeed a first unit column $x$ can be sent to $e_1$ by reflection in $x-e_1$ when that normal is nonisotropic. Otherwise reflection in $x+e_1$ sends it to $-e_1$, followed by reflection in $e_1$. The two candidate squared norms sum to four. Continue in the orthogonal complement of $e_1$. A determinant-positive product has even length and can be padded with repeated pairs to length $2n$. The product map from $2n$ nonisotropic vectors is regular on an irreducible rational open of affine space, surjects on geometric points of the positive component, and maps rational tuples to rational matrices. A fixed rational reflection gives the negative component. This proves the assertions. In the real topology one can likewise approximate the normals of a real factorization by rational normals.

Consequently a single successful geometric frame gives a nonempty dense open $W_c$ and a rational point of $W_c$. In the fiber of a rational frame the success open is defined over the rationals. If geometrically nonempty it has a rational point by density on $\mathbb P^7$. The criterion then completes a rational flag. One may intersect with any independent dense-open separation requirement in the same component, using the earlier mixed-spanning proof for a regular labeling. Rational points themselves need not be Zariski open. A real or complex witness leads to some rational frame, without requiring the original nonrational frame to support rational choices over $\mathbb Q$.

**Quantifiers.** A successful frame in one component proves the conclusion there. A statement for every component and labeling requires a witness for each such pair. Theorem 33.3 or a valid small-block test is sufficient to supply a witness. Neither is shown necessary. A strictly weaker *proof obligation for an arbitrary system* is distinct from proving that the sets of mixed labelings admitting the different kinds of witnesses are strictly nested. The order-20 frequency tables concern the recorded samples only.
