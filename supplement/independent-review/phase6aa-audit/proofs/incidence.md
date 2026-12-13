# Item 117 • Lemma 32.4 with the strengthened geometric hypotheses

**Result.** The original lemma and the proposed strengthening both pass. Finiteness of the low-rank locus is unnecessary under the stronger pointwise kernel condition below. These are sufficient conditions at a chosen frame. The order-12 flag census does not by itself certify these geometric hypotheses.

## Statement and notation

Work over an algebraic closure of a characteristic-zero ground field. Let $V$ have dimension 12. Let $N$ be a three-dimensional space of quadrics with common zero $P$. For $K\in N$, use $K_x=B_K(x,-)$ as a row in $V^*$ and $\kappa_K:V\to V^*$ for $x\mapsto K_x$. Assume

1. $K\mapsto K_P$ maps $N$ injectively onto $N_P\subset V^*$.
2. Every geometric projective member has rank at least seven.
3. At **every** rank-seven or rank-eight member $[K]$, with $D=\ker\kappa_K$, the map
   \[
     \beta_K:N\longrightarrow D^*,\qquad K'\longmapsto K'_P|_D
   \]
   has kernel exactly the line through $K$. This is condition (b).

Set $T=\operatorname{ann}(N_P)\subset V$, the nine-dimensional tangent at $P$. On a nonempty Zariski-open subset of $T$ some $G$ has $G(v)\ne0$. For every such $G$, all three tests in [Criterion 32.3](criterion.md) then hold. Over the original field, when the forms and center are rational, one can choose rational $v,G$ and obtain a regular flag.

## Exact preimage dimension and incidence

For $r=\operatorname{rank}K$, linear algebra gives
\[
 \dim\kappa_K^{-1}(N_P)
 =12-r+\dim(N_P\cap\operatorname{im}\kappa_K)
 \le 15-r.
\]
Symmetry gives $\operatorname{im}\kappa_K=\operatorname{ann}(D)$ by inclusion and dimensions. Under (b) and injectivity at $P$, the intersection $N_P\cap\operatorname{ann}(D)$ is exactly $\langle K_P\rangle$, of dimension one. As $K_P\ne0$, $P\notin D$. Hence
\[
 \kappa_K^{-1}(N_P)=D\oplus\langle P\rangle,\qquad
 \boxed{\dim\kappa_K^{-1}(N_P)=13-r}.
\]
The actual incidence fiber has the additional constraint $v\in T$. Since $P\in T$ and the image of $N_P$ on $D$ has dimension two by (b),
\[
 \dim\big(T\cap\kappa_K^{-1}(N_P)\big)
 =1+\dim(D\cap T)=1+(12-r-2)=11-r.
\]
In particular, the asserted $13-r$ applies to the full preimage before intersecting with the tangent.

For the closed incidence $I=\{([K],v)\in\mathbb P(N)\times T:\kappa_K(v)\in N_P\}$, the equation comes from projection to the fixed quotient $V^*/N_P$. The following bounds suffice.

| Geometric rank | Full preimage dimension | Fiber dimension in $T$ | Upper bound on incidence dimension |
|---|---:|---:|---:|
| 7 | 6 | 4 | 6 |
| 8 | 5 | 3 | 5 |
| at least 9 | at most 6 | at most 6 | 8 |

Each parameter stratum has dimension at most two. The fiber estimates and the dimension bound for a morphism on each locally closed stratum give $\dim I\le8$. Even using the full preimage alone for all rows gives the required upper bound of eight. The projection to $T$ is closed by projectivity of the first factor, and is proper as a subset since $\dim T=9$.

The original lemma's assumptions provide another count. Ranks at most seven are absent, the finitely many rank-eight parameters contribute at most $15-8=7$ dimensions, and the larger ranks contribute at most eight. The strengthening replaces this use of finiteness by (b) at both low ranks. It does not require that the rank-seven or rank-eight strata be zero-dimensional.

## All three tests at a generic root

For a rank-$r$ quadratic form, a totally isotropic subspace $U$ maps to a totally isotropic subspace in the nondegenerate $r$-dimensional quotient by the radical. Its image has dimension at most $\lfloor r/2\rfloor$, by inclusion in its own orthogonal complement. Thus
\[
 \dim U\le (12-r)+\lfloor r/2\rfloor
 =12-\lceil r/2\rceil .
\]
Equality forces the entire radical to be in $U$. Indeed the dimension contribution from $U\cap D$ must then be $12-r$. Characteristic zero makes vanishing of the quadratic form on a subspace equivalent to vanishing of its polar pairing there.

Under the rank lower bound, $T$ of dimension nine cannot be totally isotropic for any nonzero member. Select one fixed nonzero form and exclude its zero set on $T$. The complement meets the open avoiding the incidence projection by irreducibility of $T$. This supplies a pivot, and the rest of the proof works for **every** pivot $G$ with $G(v)\ne0$.

First put $N_v=\{K\in N:K(v)=0\}=\langle H_1,H_2\rangle$. Failure of either rank four of $T_1$ or nonvanishing of $G_P$ on $S=\ker T_1$ makes
\[
 G_P,\ (H_1)_P,\ (H_2)_P,\ (H_1)_v,\ (H_2)_v
\]
dependent. The first three are independent, so some nontrivial combination of the last two lies in $N_P$. This produces a nonzero $K\in N_v$ with $K_v\in N_P$, excluded by the choice of $v$.

Now $\dim S=8$. If the two restricted quadrics on $S$ are dependent then some nonzero $K\in N_v$ vanishes on all of $S$. The isotropic bound forces $r\le8$, hence $r=7$ or $r=8$. At rank seven the radical has dimension five and the quotient contributes at most three. At rank eight the corresponding dimensions are four and four. In either case dimension eight attains the bound, so $D\subset S$. Every $K'\in N_v$ satisfies $K'_P|_S=0$ by the definition of $T_1$. Consequently $N_v\subseteq\ker\beta_K$. A two-dimensional space cannot lie in the single line $\langle K\rangle$. This proves the third test.

For rational data, the incidence and all rank tests are defined over the ground field. The initial tangent is an affine vector space, whose rational points are dense over an infinite field. A rational root in the open admits a pivot among the original basis forms. The rational version of Criterion 32.3 then supplies the child and the remaining linear choices. The argument uses no extrapolation of finite-field point samples.

## Scope corrections for §7

* **Comparison to (R).** With three forms and threshold $L=10$, (R) asks that rank at most nine occur in dimension at most one, rank at most eight in dimension at most zero, and rank at most seven nowhere. In the mixed family $F_0=\operatorname{diag}(I_4,-I_8)$ is invertible. Thus the determinant polynomial is nonzero on the projective plane of forms, and the rank-at-most-nine locus lies in a proper closed subset of that plane. The dimension-at-most-one condition is automatic here. Consequently the **original** hypotheses (i)–(iii) of Lemma 32.4 imply (R) in this family. Uniform rank at least nine suffices here too. The note's incomparability assertion overlooks the invertible norm form. The strengthened proof above explicitly allows rank seven under (b) and does not invoke (R). No example realizing every logical possibility in the mixed family is claimed.
* **Meaning of (b).** The line $\langle K\rangle$ always lies in the restriction kernel by symmetry. The code in [netstruct.py](../inputs/scripts/A30/netstruct.py) tests for image rank two on the computed radical at rank-eight prime-field points. It does not test every geometric point or check (b) at rank seven. Such scans cannot verify the strengthened hypothesis over the algebraic closure.
* **Aligned block interpretation.** The absence of cross terms for a signed permutation is exact. Each output row uses just one multiplication block, so in each squared marking the quaternion and octonion variables do not couple. For $K=aF_0+bF_D+cF_A$, the relevant multiplicities are the **geometric** eigenspace dimensions of $bW_D+cW_A$ at $n(b+c)-a$ and $bZ_D+cZ_A$ at $a$. Their sum is the nullity of $K$. Over the algebraic closure a symmetric matrix need not be diagonalizable, so one cannot substitute algebraic multiplicities without justification. The original minimum rank eight requires nullity at most four. The strengthened minimum rank seven allows nullity five, subject to (b) at ranks seven and eight.

The lemma is conditional on the particular frame. A successful flag at a frame proves neither this frame's geometric hypotheses nor their existence in either determinant component. A flag census suffices independently of Lemma 32.4.
