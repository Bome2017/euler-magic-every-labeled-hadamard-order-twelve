# Item 116 • Direct criterion for a fixed root

**Result.** Criterion 32.3 passes for characteristic zero and over $\mathbb F_p$ for primes $p>6$. It characterizes completion to a full regular flag with the specified root and pivot. It imposes no pencil-rank hypothesis. An unsuccessful root need not obstruct other roots, and the line shortcut of polar descent is outside this equivalence.

## Incidence and the final rank test

Write $M_x=B_M(x,-)$ for the polar row of a quadratic form $M$, so $dM(x)=2M_x$. Work in characteristic different from two. Let $N$ be a three-dimensional space of quadratic forms on a twelve-dimensional vector space, vanishing at $P$. At the fixed root require $M_P(v)=0$ for all $M\in N$, and choose $G\in N$ with $G(v)\ne0$. Correct the other two members of a basis starting with $G$ by subtracting their values at $v$ times $G/G(v)$. The resulting $H_1,H_2$ form a basis of $N_v=\{K\in N:K(v)=0\}$. Put
\[
 T_1=[(H_1)_P,(H_2)_P,(H_1)_v,(H_2)_v]_{\rm rows},
 \qquad S=\ker T_1 .
\]
The first two tests are $\operatorname{rank}T_1=4$ and $G_P|_S\ne0$. Together they are equivalent to rank five after appending $G_P$ to $T_1$. In particular they imply independent original gradients at $P$. Rank four ensures independent child gradients at $v$ on $\ker (H_1)_P\cap\ker (H_2)_P$. Both statements follow because the annihilator of a kernel is the row span of its defining matrix.

Let $w\in S$ be transverse, so $G_P(w)\ne0$. Set $h_i=H_i(w)$ and assume $(h_1,h_2)\ne(0,0)$. Choose $G_1=a_1H_1+a_2H_2$ with $a_1 h_1+a_2 h_2\ne0$, and $J=h_2H_1-h_1H_2$. Then $J,G_1$ form a basis of $N_v$, since the determinant of the change is $a_1 h_1+a_2 h_2$. The rows of $T_1$ together with $J_w$ therefore span exactly the rows
\[
 (H_1)_P,\ (H_2)_P,\ J_v,\ J_w,\ (G_1)_v.
\]
Rank five means the leaf on $W_2=\ker (H_1)_P\cap\ker(H_2)_P\cap\ker J_v$ is regular at $w$ and $(G_1)_v$ is nonzero on its tangent. One can choose $u\in W_2$ with $J_w(u)=1$ and $z\in W_2\cap\ker J_w$ with $(G_1)_v(z)=1$ by two linear solves. These are exactly the leaf and second transversality requirements. Conversely a full regular flag has these ranks and pairings. Under rank four of $T_1$, the final rank-five condition is simply $J_w|_S\ne0$.

## Necessity and sufficiency

Write $f=H_1|_S$ and $g=H_2|_S$. For necessity, if they are dependent, the pair $(f,g)$ is a constant pair of multiples of one form, including the cases where one or both are zero. For every $w\in S$ the form $g(w)f-f(w)g$ vanishes identically on $S$. Its polar row at $w$ vanishes on $S$, contradicting the final rank requirement. The first two tests are already necessary by the incidence conditions. Thus the third test is independence of $f,g$.

Conversely suppose all three tests hold. In linear coordinates on $S$, let
\[
 \Omega=f\,dg-g\,df .
\]
This polynomial one-form is nonzero. Indeed write $f=ha$, $g=hb$ using a homogeneous gcd, with $a,b$ coprime of common degree $d\in\{0,1,2\}$. If $\Omega=0$, cancellation of $h^2$ in the polynomial domain gives $a\partial_i b=b\partial_i a$ for all $i$. Coprimality forces $a\mid\partial_i a$, impossible for a nonzero derivative of lower degree. Euler's identity now gives $d a=0$. In characteristic zero or odd characteristic the only possibility is $d=0$, contrary to independence. This also verifies the nonvanishing of the differential of $g/f$ in the fraction field in characteristic zero.

Take any nonzero component $\Omega_i$. Then
\[
 \Phi=\Omega_i\,f\,(G_P|_S)
\]
is a nonzero polynomial of degree six. At any $w$ for which $\Phi(w)\ne0$, both transverse root pairing and first child pivot are nonzero. For this point, **freezing** $h_i$ in the definition of $J$, one has $2J_w|_S=-\Omega(w)\ne0$. Consequently the final rank is five. The freezing is important because differentiating $g(w)f(w)-f(w)g(w)$ as a function of $w$ would give zero.

Over an infinite field the nonvanishing locus is a nonempty open with rational points. Over $\mathbb F_p$ the Schwartz–Zippel estimate gives at most $6p^7$ zeros on the eight-dimensional $S$. For completeness, write the polynomial in its last coordinate with degree $j$. The leading coefficient has degree at most $6-j$ in the first seven coordinates. By induction at most $(6-j)p^6$ first-coordinate tuples kill it, each allowing at most $p$ final entries. On the other tuples there are at most $j$ choices. This gives the bound, starting with the univariate root bound. Hence at least a $1-6/p$ fraction of $S$ works for $p>6$. The proof gives no positive fraction at $p=3,5$. The modular flag argument uses odd characteristic for polar rows. In characteristic two one must not identify independent differentials with the displayed symmetric matrix rows.

## Modular and rational interpretations

For odd $p>6$, a modular root pass guarantees a full modular flag even without storing a child. For exact rational forms and center over $\mathbb Z_{(p)}$ with the prescribed reduction, choose pivot columns whose modular determinants are nonzero. Lift the free coordinates of $v$ and solve its three kernel equations exactly. Recompute the corrected forms with the lifted pivot unit. Lift $w$ using the four-row kernel in the same manner, then use the leaf's independent rows to solve for auxiliary vectors. Each solve is integral at $p$ by Cramer's rule. Alternatively, after lifting $v$, form a kernel basis with free columns set to the identity for $T_1$. The two remaining tests pass over $\mathbb Q$ since the successful modular pairing and restriction minor remain nonzero. Use characteristic-zero sufficiency to choose $w$. No geometric rank computation or probabilistic premise enters these deductions.

## Implementation audit

[flag.py](../inputs/scripts/A30/flag.py), lines 100–141, implements the stated root test. The input contract requires a common zero, the tangent equations for $v$ and a basis change $R$ of full rank. The caller must establish them. The [archived sample driver](../inputs/scripts/A30/run_crit3.py) checks frame-gradient rank, and rand_root uses the root kernel and a determinant test. The correction coefficients in crit3 are the two ratios modulo $p$. The right-kernel basis is obtained with identity free coordinates and pivot negatives. Its transpose as stored in Sb has eight columns. The matrix products are the two restrictions. Vectorizing only the upper triangles is injective on symmetric matrices, and independence is unchanged by the invertible factor of two on off-diagonal polynomial coefficients. The imported [rankp](../inputs/scripts/A29/pencil.py) uses nonzero pivots, modular inverses and elementary operations. Intermediate products here fit signed 64-bit arithmetic at the recorded primes. For example a length-12 product of reduced rows is bounded by $12(p-1)^2$. Products in the corrected rows are reduced before the next multiplication.

The helper flag_from_root checks rank of $[T_1;J_w]$. The explicit flag_once orders the five final rows as in the displayed list. They are equivalent because the change of basis is invertible. The reference to a “sixth row” in §5a is unnecessary. There are five independent final rows in these tests. A finite number of unsuccessful child trials alone cannot disprove a root.

The [archived tally](../inputs/logs/A30/crit3_vs_child_search.log) records 3,378 successful root and child tests and 222 choices with $G(v)=0$ among 3,600 attempts. The latter are excluded before the three tests. Consequently this comparison supplies no negative examples of the three conditions after pivot validation. This tally is a reading of the frozen evidence, separate from the proof above. No higher-order search was repeated for this audit.
