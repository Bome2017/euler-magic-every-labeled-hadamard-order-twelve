# Item 144 · Theorem 36.3 and Corollary 36.4

**Verdict.** Retain Theorem C and its corollary. The argument in note 36 §4 works at a real mixed frame. At a rational frame the rational conclusion requires the defining data to be rational. Two details dropped in the shortened Appendix A proof should be restored before integration. Specify the fixed direction in the translation argument and the incidence whose fibers are uniformly bounded.

The manuscript references here are to the pinned source at `ad329bcf0377b054da4b6b166f57a98fb1e31684`, especially `manuscript/conditional.tex` lines 34–83 and `manuscript/restricted.tex` lines 1–32, 58–85, 147–164. We use the accepted restricted-net Theorem A and the openness of successful roots.

## Precise domain and conclusion

Let the mixed net be defined over the reals, with $F_0=I_4\oplus(-I_8)$ and common zero $P=e_0+e_4$. Assume (F1), injectivity of $K\mapsto\bar K$ on $N$ (noncompression), and finiteness of the geometric projective locus
\[
 R_2=\{[K]\in\mathbb P(N):\operatorname{rank}\bar K\le2\}.
\]
Then the successful root classes form a nonempty Zariski-open, hence dense, subset of $\mathbb P(U)$, and there is a real successful root. If the defining data are rational there is a rational one. The proof uses the signature of a **real** quadratic space. It does not prove the pointwise assertion for an arbitrary fixed complex frame.

The manuscript's `family.tex` lines 5–10 allow real multiplication matrices. For the arithmetic assertions explicitly fix rational multiplication matrices, for example the integral tables used in the checks. A rational conjugator by itself does not ensure rational coefficients when arbitrary real generators are allowed. The unqualified rational-root conclusion in note 36 should carry this field convention.

## 1. Real failures and the radical

By (F1), $N$ has dimension three, $T=\operatorname{ann}N_P$ has dimension nine and $U=T/\langle P\rangle$ has dimension eight. Since the ambient form $F_0$ is nonsingular, $\dim T^{\perp_{F_0}}=3$, and the radical of $F_0|_T$ has dimension at most three. Factoring out its radical vector $P$ leaves the rank unchanged. Write $F=\overline{F_0}$, so $\operatorname{rank} F\ge6$.

Work on the dense open $\Omega$ of admissible classes satisfying (1) and (2) given by Theorem A. Its complement is a proper closed subset of $\mathbb P^7$. For a real failure of (3) in $\Omega$, choose a real lift $v$, a real pivot and a real basis $H_1,H_2$ of $N_v$. Their restrictions to the real eight-space $S$ give a real matrix with two columns. Dependence after complexification forces dependence over the reals by the minor criterion. Thus there is a nonzero **real** $K\in N_v$ with $K|_S=0$.

The two rows $(H_i)_v$ remain independent on $T$ by the five-row test, since $\operatorname{ann}T=N_P$. Thus $S\cap T$ is seven-dimensional and contains $P$. The six-space $A_v=(S\cap T)/\langle P\rangle$ is totally isotropic for $Q=\bar K$. Also $Q(\bar v)=0$. Noncompression gives $Q\ne0$, and polarization gives $r=\operatorname{rank}Q\le 2(8-6)=4$. For $r\le2$ we need only the finitely many proper quadrics $Z(\bar K)$ for real $[K]\in R_2$.

Suppose $r=3$ or $4$. In the complexification an isotropic subspace has dimension at most $(8-r)+\lfloor r/2\rfloor=6$, by passage to the nondegenerate quotient. Adjoining the radical $D=\operatorname{rad}Q$ to $A_v$ preserves isotropy. Consequently $D\subseteq A_v$ over the reals as well. Its dimension is $8-r\ge4$.

## 2. The real signature step

Since $(F_0)_P$ belongs to $N_P$, $T\subseteq P^{\perp_{F_0}}$. The map $U\hookrightarrow P^{\perp_{F_0}}/\langle P\rangle$ is injective and preserves the quadratic form. In coordinates the ambient hyperplane satisfies $q_0=u_0$. Quotienting the common coordinate leaves three positive and seven negative squares. Thus the ambient quotient has signature $(3,7)$, irrespective of degeneracy of the further restriction to $U$. Projection onto its three positive coordinates is injective on any real totally isotropic subspace. Since $\dim D\ge4$, one may fix a real $d\in D$ with $F(d)\ne0$. This is why it is essential to start with a real obstructing member.

## 3. The cubic cuts a proper subset

Fix such $K$ and $d$. Complete $K,F_0$ to a basis of $N$ with $L$ chosen from its original generators. They can be completed because their restricted ranks differ. Write $J=\bar L$. For $x=\bar v$,
\[
 M=F(x)L-J(x)F_0\in N_v.
\]
All $M\in N_v$ have polar row at $v$ killing $S\cap T$. As $D\subseteq A_v$, this yields
\[
 C_d(x)=F(x)B_J(x,d)-J(x)B_F(x,d)=0.
\]
This derivation needs no division by $F(x)$, including at roots where it vanishes.

Use the **complex affine cone** $Q(x)=0$ for translation. A homogeneous quadratic of rank at least three cannot be a product of linear forms over $\mathbb C$. Thus $Q$ is irreducible and reduced, its ideal is prime, and its projective zero set has dimension six. Suppose $C_d$ vanished identically on the cone. For each complex $x$ with $Q(x)=0$, $x+td$ remains on the cone for all $t$. With the **same fixed** $d$, the polynomial $F(x+td)$ has nonzero leading coefficient $F(d)$. In $\mathbb C(t)$,
\[
 \frac{d}{dt}\frac{J(x+td)}{F(x+td)}
   =\frac{2C_d(x+td)}{F(x+td)^2}=0.
\]
Characteristic zero makes the quotient constant in $t$. Comparing quadratic coefficients fixes that constant as $\lambda=J(d)/F(d)$ independently of $x$. The polynomial identity at $t=0$ now gives $J(x)=\lambda F(x)$ even if $F(x)=0$. The radical ideal of the cone is $(Q)$, so $J-\lambda F=\mu Q$ by degree. This contradicts the linear independence of the three restrictions. Hence $Z(Q)\cap Z(C_d)$ has complex projective dimension at most five. Its real points have semialgebraic dimension at most five. No density of real points on a possibly singular quadric is assumed.

## 4. The incidence and the dimension count

The underlying incidence is defined without selecting $d$ or $L$ as arbitrary functions of $K$. In real projective coordinates take
\[
 \mathcal I=\left\{([K],[x]): [x]\in\Omega,\ r\in\{3,4\},
 Q(x)=0,\quad B_{\bar M}(x,z)=0\text{ for all }M\in N_v,
 \ z\in\operatorname{rad}Q\right\}.
\]
The equations are intrinsic because evaluation and polarization descend on $T$. This set is semialgebraic. On each projective coordinate chart choose a nonzero pivot evaluation for the basis of $N_v$, and an invertible rank minor for a basis of the radical. On these finitely many charts the two bases have rational-function entries with nonzero denominators. The universal pairing condition amounts to finitely many polynomial equations after clearing those denominators.

For a fixed real $[K]$ in this base the fiber lies in the intersection in §3 for **any one** permitted $L,d$, so it has dimension at most five. The real base has dimension at most one since the closed rank-at-most-four locus in the parameter plane misses $[F_0]$. The semialgebraic fiber-dimension bound gives $\dim_{\mathbb R}\mathcal I\le1+5=6$, and projecting to $\mathbb P(U)(\mathbb R)$ cannot raise that dimension.

There is also a direct chart justification of the dimension step if avoiding a separate semialgebraic citation. On each rank chart use a radical basis and its pairwise sums as a finite list of choices for $d$. By polarization at least one has $F(d)\ne0$ at every real parameter. Require that inequality and an independent choice of $L$ on each resulting chart. Complexify the charts with these nonvanishing conditions retained. The same fixed-direction argument bounds each complex fiber by five. Each chart incidence thus has dimension at most six and the closure of its projected image has dimension at most six. The finite union covers the real failures under consideration.

## 5. Properness, rational points and the corollary

The complement of success is algebraic because the three tests are successive nonvanishing conditions in local minor charts. Its real points lie in the union of the complement of $\Omega$, finitely many proper real quadrics, and the projection of $\mathcal I$. Each has real dimension at most six. The union cannot cover $\mathbb P^7(\mathbb R)$ of dimension seven. This proves existence of a real successful class and hence properness of the algebraic failure locus. It does not require that the projected real incidence itself be Zariski closed. At rational data the root space is rational projective space and its rational points are Zariski dense. A rational successful class lifts by linear algebra to a rational representative in $T$. The root criterion then gives a rational regular flag.

For Corollary 36.4, the contrapositive and the rank-two dichotomy give a line if every root fails. The converse is not asserted. On the (F1) locus the tangent quotient is a vector bundle, and the size-three minors define a relative closed subset of the projective parameter plane. Upper semicontinuity of fiber dimension for that projective family gives openness of finiteness, including empty fibers. In the conditional existence reduction, retain (F1) and noncompression and weaken **only** the finiteness requirement from $\mathcal B$ to $R_2$. If separate witnesses are allowed, intersect the nonempty opens within the same irreducible determinant component and use rational density there to choose a real rational frame. This allows complex witnesses of open conditions without applying the signature argument at a complex frame. No existence claim for unsolved orders follows.

## Appendix A integration

* At `conditional.tex` lines 34–37 specify real frame data and the rational specialization described above.
* At lines 63–69 give the derivative with a single fixed $d$, compare leading coefficients and invoke geometric irreducibility and reducedness on the complex cone.
* At lines 69–71 restore the uniformly defined incidence of note 36 §4, with fibers **contained** in the cubic sections. State the chart or semialgebraic dimension argument. Merely assigning one arbitrary cubic per fiber does not establish that the family is semialgebraic.
* At lines 79–83 retain (F1) and noncompression and explain the same-component open intersection. Remove the pending-review label for this theorem after integration.
