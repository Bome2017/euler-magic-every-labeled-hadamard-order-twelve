# Restricted net · Items 136–138

[Note 35, §§2–3](../inputs/notes/35_restricted_net_theorems_A_B.md) · Accepted earlier incidence argument (private research repository, commit `ccf8fc9`, `phase6ab-audit/proofs/root.md`)

**Verdict.** Theorems A and B hold in the stated mixed setting. Lemma 35.1 must quantify over nonzero **original members** $K$, allowing $\bar K=0$. The assertion that Theorems B and 33.3 are incomparable is false. The hypotheses of B imply those of 33.3. This changes the interpretation of the 17 frames in §5, without affecting the positive certificates for B.

## Setting

Use a rational frame for rational-root conclusions. Compute incidences, dimensions, irreducible components and finiteness geometrically, over an algebraic closure of characteristic zero. Let $V$ have dimension twelve. Let $P\ne0$ be the common zero of the three quadrics in the mixed system. The space $N$ they span contains the nonsingular norm form $F_0$. Use $K_x=B_K(x,-)$ with $B_K(x,x)=K(x)$. By (F1), $K\mapsto K_P$ identifies $N$ with the three-dimensional row space $N_P\subset V^*$. Its annihilator $T$ has dimension nine. Conversely $\operatorname{ann}(T)=N_P$ by inclusion and dimension. We have $P\in T$ and $K_P|_T=0$ for every $K\in N$. Thus $K|_T$ descends to $\bar K$ on $U=T/\langle P\rangle$ of dimension eight, preserving rank. Noncompression means the linear restriction map $N\to\operatorname{Sym}^2 U^*$ is injective. Extending the field preserves this test.

## 136 · Lemma 35.1

At an admissible $v\in T$ some member has nonzero value. Let $H_1,H_2$ be a basis of $N_v=\ker(K\mapsto K(v))$ and take $G\notin N_v$. Write $S$ for the common kernel of the four rows $(H_i)_P,(H_i)_v$. Since $\operatorname{ann}(S)$ is their span, tests (1) and (2) hold jointly exactly when the five rows obtained by adjoining $G_P$ are independent. The three rows at $P$ already form a basis of $N_P$. The five are dependent exactly when some $0\ne K\in N_v$ has $K_v\in N_P$.

By symmetry $K_v(P)=K_P(v)=0$. Thus $K_v|_T$ is the pullback of $B_{\bar K}(\bar v,-)$ along $T\to U$. Membership $K_v\in N_P$ is equivalent to $\bar v\in\operatorname{rad}\bar K$. Conversely this last condition alone implies $K(v)=\bar K(\bar v)=0$, so $K\in N_v$ automatically. The precise test is therefore
\[
 (1)\land(2)\quad\Longleftrightarrow\quad
 \forall\,K\in N\setminus\{0\},\quad \bar v\notin\operatorname{rad}\bar K .
\]
It is independent of the lift, scale and pivot. If a nonzero $K$ compresses, its restricted form is zero and its radical is **all** of $U$. Every admissible root fails the conjunction. Saying only “no nonzero $\bar K$” would omit this obstruction. In fact, under compression the image space has dimension one or two and contains $\bar F_0$ of rank at least six. The rank-one points in the projectivized image are finite by the argument below. The remaining nonzero image forms have ranks at least two, and their projective kernel incidence has dimension at most $1+5=6$. Thus a generic admissible root avoids the radicals of all nonzero image forms even though the five-row test fails. The distinction is substantive.

## 137 · Theorem A

Because $F_0$ is nonsingular, the orthogonal complement of $T$ for this form has dimension three. The radical of $F_0|_T$ has dimension at most three, giving $\operatorname{rank}\bar F_0\ge9-3=6$. Assume noncompression. The projectivized restriction is then an isomorphism onto a plane of forms. Consider the closed incidence
\[
 I=\{([K],[\bar v]):B_{\bar K}(\bar v,-)=0\}
 \subseteq\mathbb P(N)\times\mathbb P(U).
\]
Over rank $s$ the projective fiber has dimension $7-s$, empty at $s=8$.

* Rank zero is absent.
* There are at most two projective rank-one points. Three noncollinear ones would span the plane, forcing every member to have rank at most three. For a collinear triple, two distinct rank-one forms are scalar multiples of squares of independent linear forms. In coordinates beginning with those forms, any linear combination with both coefficients nonzero has rank two. Hence their line has only the two original rank-one points.
* The closed locus of rank at most two misses $[\bar F_0]$, so has dimension at most one.
* The rank-at-least-three part has base dimension at most two.

The respective nonempty strata contribute at most $0+6$, $1+5$ and $2+4$ dimensions. The image in $\mathbb P(U)$ is closed by projectivity and has dimension at most six. The base locus is also proper since it lies in $Z(\bar F_0)$. Their complement in the irreducible $\mathbb P^7$ is a dense open of admissible roots passing (1) and (2). Conversely compression rules out every such root by item 136. This establishes the equivalence **for generic roots**. It does not guarantee either test for a particular random root or establish condition (3).

## 138 · Theorem B

Suppose (F1), noncompression and finiteness of the geometric joint locus
\[
 \mathcal B=\{[K]\in\mathbb P(N):\operatorname{rank}K\le8,\quad
                                  \operatorname{rank}\bar K\le4\}.
\]
Take an admissible root passing (1) and (2). Then $\dim S=8$. The restrictions $(H_1)_v|_T,(H_2)_v|_T$ are independent by the five-row test, since a dependence would give a nonzero combination in $\operatorname{ann}(T)=N_P$. Thus $S\cap T$ has dimension $9-2=7$. It contains $P$ by symmetry and $v$ by admissibility and the choice of $H_i$.

If (3) fails, some nonzero $K\in N_v$ vanishes identically on $S$. A quadratic form vanishing on a dimension-$m$ subspace of a dimension-$d$ space has rank at most $2(d-m)$ by polarization. Its matrix has a zero $m\times m$ principal block in adapted coordinates. Apply this to $S$ and then to the six-dimensional $(S\cap T)/\langle P\rangle$ in $U$. This gives ranks at most eight and four, respectively. Therefore $[K]\in\mathcal B$ and $\bar K(\bar v)=0$.

Noncompression guarantees each such $\bar K$ is nonzero even over the algebraic closure. The excluded zero sets form a finite union of proper hypersurfaces. Removing them from the dense open in Theorem A leaves a nonempty open in $\mathbb P^7$. Rational points of this projective space are Zariski dense for a rational frame. A rational lift in $T$ exists by ordinary linear algebra, and Criterion 32.3 then completes the rational flag. No converse follows from this step.

**Finiteness and openness.** By definition $\mathcal B\subseteq X_8$. Since $[F_0]\notin X_8$, the latter consists of at most curves and isolated points. Finiteness of $\mathcal B$ amounts to generic restricted rank at least five on every geometric curve component of $X_8$. On the (F1) locus, $T$ is a kernel bundle of constant rank and $U$ its quotient by the constant line of $P$. In local bases the minors of the original and restricted matrices define a closed subscheme in the relative projective coefficient plane. The projection is projective, so positive-dimensional fibers form a closed locus. This proves openness of finiteness relative to (F1), including empty fibers. Noncompression is open there by minors. The open-set intersection argument requires witnesses in the same irreducible component and uses the (F1) domain for the restriction tests.

## Comparison with Theorems 33.2 and 33.3

The implication from finite $X_8$ to finite $\mathcal B$ is immediate. The scalar fixtures separate these criteria once their joint certificates pass, since the scalar quaternion kernel line lies wholly in $X_8$. There is also a further implication omitted in the source.

For $0\ne K\in N$ put $D=\operatorname{rad}K$, $r=\operatorname{rank}K$, $s=\operatorname{rank}\bar K$, and
\[
 \Lambda_K=\{H\in N:H_P|_D=0\},\qquad \ell=\dim\Lambda_K.
\]
Symmetry gives $K\in\Lambda_K$, hence $\ell\ge1$. The map $N_P\to D^*$ has rank $3-\ell$ by (F1), so
\[
 \dim(D\cap T)=(12-r)-(3-\ell).
\]
We have $P\notin D$ by (F1). Both $D\cap T$ and $\langle P\rangle$ lie in the radical of $K|_T$, giving
\[
 \boxed{\quad s\le 9-\big((12-r)-(3-\ell)+1\big)=r-\ell-1.\quad}
\]
On a geometric curve in $X_8$, finiteness of $\mathcal B$ forces $s\ge5$ generically. Since $r\le8$, this requires $r\in\{7,8\}$ and $\ell\le2$. For $\ell=1$ condition (b) of Theorem 33.3 holds. For $\ell=2$ take $H$ independent of $K$ in $\Lambda_K$. Then $\bar K$ has rank at least five and is geometrically irreducible, since any product of two linear forms has rank at most two. Noncompression makes $\bar H$ independent of $\bar K$. The two quadrics cannot have a common divisor and their common zero set has codimension two in $\mathbb P^7$. This is the other alternative of Theorem 33.3. The argument works after passing to the geometric generic point of each component.

Consequently under (F1) and noncompression,
\[
 X_8\text{ finite}\quad\Longrightarrow\quad
 \mathcal B\text{ finite}\quad\Longrightarrow\quad
 \text{the curve hypotheses of Theorem 33.3}.
\]
Theorem B supplies a convenient joint-minor certificate even when a separate analysis of the curve components is costly. Every frame satisfying B, **including all 17 if the logged positive B tests pass**, is already covered mathematically by Theorem 33.3. The assertion that these frames escape every earlier criterion cannot stand. No assumption about failed modular $X_8$ or simple-spectrum tests enters this deduction. Neither kind of failed test proves that the corresponding geometric criterion fails.
