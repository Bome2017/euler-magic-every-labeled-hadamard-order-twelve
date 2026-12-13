# Integration handoff for the author and Duet

**Retain Appendix A.** The note 36 proof of Theorem C survives. Its shortened manuscript version needs the uniform incidence and the fixed-direction argument below. The main order-twelve theorem does not depend on this appendix. These are suggested source edits, with no changes made to the manuscript branch.

## 1. Appendix A

In [conditional.tex](inputs/manuscript/conditional.tex) identify the frame as real, the rank loci as geometric, and the rational conclusion as applying when the forms, $P$ and the frame data are rational. Maintain (F1) and noncompression. One way to fix the coefficient issue throughout the manuscript is to specify the actual integral signed multiplication tables at the start of [family.tex](inputs/manuscript/family.tex).

### Theorem C, around lines 63–71

After the displayed cubic, the following gives the missing details with the existing notation. Use $Z_1$ for the exception set including inadmissible classes, and keep the earlier construction of $A_v$ and $D$.

~~~tex
Fix the real member $K$ and the above choice of $d$ and $L$. Write
$Q=\Kb$, $F=\overline{F_0}$ and $J=\overline L$. Since $\rank Q\ge3$,
the complex quadric $Z(Q)$ is irreducible and reduced. If $C_d$ vanished
identically on it, then for every $x$ on its affine cone the line
$x+td$ would remain on the cone, and in $\C(t)$ we would have
\[
 \frac{d}{dt}\frac{J(x+td)}{F(x+td)}
   =\frac{2C_d(x+td)}{F(x+td)^2}=0 .
\]
The denominator of the ratio has leading coefficient $F(d)\ne0$.
Comparing the quadratic coefficients shows that the constant ratio is
$J(d)/F(d)$ for every such $x$. Thus $J-(J(d)/F(d))F$ vanishes on the
cone, hence is a multiple of $Q$ by primeness and degree. This contradicts
noncompression. Consequently $Z(Q)\cap Z(C_d)$ has complex projective
dimension at most five.

To count the real failures uniformly, take the real incidence of
$([K],[x])$ with $[x]=[\bar v]\notin Z_1$, $\rank Q\in\{3,4\}$,
$Q(x)=0$, and
\[
 B_{\overline M}(x,z)=0\quad\text{for all }M\in N_v
       \text{ and all }z\in\rad Q .
\]
These conditions are semialgebraic: use a nonzero evaluation pivot for
$N_v$ and fixed nonzero rank minors for the radical on finitely many
charts. For fixed $[K]$ the fibre is contained in the cubic section
just considered, hence has real dimension at most five. The parameter
locus has real dimension at most one since the rank-at-most-four locus
misses $[F_0]$. The semialgebraic fibre dimension bound gives dimension
at most six for the incidence and its projection.
~~~

Finish by including the finitely many proper quadrics from $R_2$ and $Z_1$. Their union with that projection cannot cover real projective seven-space. The failure locus is closed by the root criterion, so it is proper. Rational projective density and a rational lift apply for data over $\mathbb Q$. One need not show the projected real incidence is Zariski closed. The [proof review](proofs/theoremC.md) also gives a finite-chart argument if desired.

For Corollary A.4, replace only (E3) by finiteness of $R_2$. Retain (F1), noncompression and the same determinant component. Finiteness is open by the projective incidence on the tangent quotient bundle. If using separate witnesses, first intersect the opens in the component and choose a rational real frame there. Avoid applying a real signature argument to arbitrary fixed complex frames.

### Proposition A.5, around lines 85–97

Specify $L\subset\PP(N)$ with the stated quaternion and octonion block properties. Under noncompression its image in the restricted net is also a line. The witness can be kept as supporting evidence. The proof below does not need uniqueness of the intersection at every root.

~~~tex
All members of $L$ have rank at most four, since the quaternion block
vanishes and the five-minors of the octonion block vanish generically
on the line, hence identically. For any admissible $v$ choose a nonzero
$K$ representing a point of $L\cap\PP(N_v)$, even if the lines coincide.
Then $K(P)=B_K(P,v)=K(v)=0$. If (1) holds, $K_P,K_v$ are independent
by the four-row test. Modulo $\rad K$, the images of $P,v$ span a
totally isotropic two-plane $I$. The nondegenerate quotient has
dimension at most four, hence exactly four, and $I^\perp=I$.
The image of $S$ lies in $I^\perp$, so $K|_S=0$ and (3) fails.
Thus no admissible root succeeds.
~~~

Use the point data from [witnesses/check.log](witnesses/check.log). If retaining the openness argument instead, specify the chart where the line generator evaluations are not both zero. The witness conditions hold there. Do not infer any converse or classification beyond the observed cohorts.

## 2. Necessary local corrections outside the appendix

| Source | Integration edit |
|---|---|
| family.tex 5–10, 134 and restricted.tex 199–209 | Specify the signed integral Cayley–Dickson matrices actually used. Anticommutation is for distinct **positive** indices. The aligned block matrix has signed variables at its **nonzero** entries. Choose an independent third form in the spanning invocation. |
| family.tex 182–204, 215–224 | Use a polynomial numerator and denominator regular in the chosen chart with $d(0)\ne0$. For the leaf take $y=z\in W_2\cap\ker J_w$ with $(G_1)_v(z)=1$ as already constructed. Otherwise the displayed derivative need not equal $y$. Use degree **at most** two. |
| family.tex 220–224 and order12.tex 102–122 | If $X_{\rm raw}(0)=\alpha P$ and $X'_{\rm raw}(0)\equiv\beta v\bmod P$, use $X(t)=\alpha^{-1}X_{\rm raw}((\alpha/\beta)t)$ for nonzero rational $\alpha,\beta$. This gives $X(0)=P$ and the desired derivative simultaneously. It preserves the degree and $Y(t_j)\to H$. For the prescribed window take $0<\varepsilon<2At_0$ or intersect the upper endpoint with $t_0$. The stated separation constant is unchanged. |
| roots.tex 97–102 | Drop the three factors of two in the polar row self-evaluations. The vanishing statements remain true. |
| main.tex 54–60, 74–76 | Use “feasible whenever the Gram scalar is positive.” At parameter zero properness fails. Reserve proper integer conclusions for the cleared specializations. Specify $n=8k+4\ge12$. |
| intro.tex 47–50 and package README | The original census gave at least one component per input. The independent audit established both components separately. The two implementations did not both establish the stronger count. |
| restricted.tex 286–288, 301–305, 320–322 | Limit validation to the traced positives and independently checked instances. Remove the blanket claim that all sufficient tests always applied. Describe the 130 as selected by the modular filter and later checked exactly. |
| obstruction.tex 94–129 | Keep seed 51 and the recovered frame. Refer to the ten reconstructed probes. Describe the 384 observations as sampled placements. Identify $R_2$ as the intended rank-two locus in the closing question, avoiding a line assumed to have rank four and generic rank at least five simultaneously. |

## 3. Evidence and status labels

Record items 142–148 in the review table using the audit commit. Update conditional.tex, intro.tex, obstruction.tex, record.tex, README.md, REVIEW.md, PROOF_EVIDENCE.md, PROVENANCE.md and the supplement guide consistently. Preserve the original working notes. Make the count-sentinel correction for the escape replay available in the supplement wrapper. The actual replay evidence is in [certificates/README.md](certificates/README.md). Distinguish written proofs, exact checks, sampled outcomes and AI-assisted review. No human referee endorsement or end-to-end formal verification is implied.
