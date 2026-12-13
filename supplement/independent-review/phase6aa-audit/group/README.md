# Item 110. Coverage of the order-12 labeling space

The reduction passes. The checker proves uniqueness of the order-12 sign Hadamard class by an elementary finite classification, verifies a pair of monomial generators entry by entry, checks the entire lifted subgroup and covers the involutions. No identification of the abstract group or external classification is used.

## Replay

Run from this directory with Python 3.10 or later and assertions enabled. No third-party package is needed.

~~~sh
set -euo pipefail
python3 -I -B check.py | diff -u check.log -
python3 -I -B derive.py
~~~

[The checker](check.py) reads the exact [two generators](generators.json) and the pinned [Hadamard matrix](../inputs/scripts/A28/h12.txt), [involution rows](../inputs/scripts/A28/sig.txt) and [orbit metadata](../inputs/scripts/A28/sigma_reps.json). [The recorded output](check.log) gives intermediate counts. The optional [reconstruction](derive.py) demonstrates how to recover the two lifts from prescribed five-entry prefixes, extending only while the column multisets after dephasing are compatible. The proof needs only the verified complete lifts. Neither program imports the original row-group sampler.

## Normal form and uniqueness

Multiplying each row and column by signs can make row zero and column zero entirely positive. The dephased matrix is then uniquely determined by the original one, since its entry at $(i,j)$ is $H_{ij}H_{i0}H_{0j}H_{00}$. The remaining eleven rows, viewed by the six negative positions among the eleven remaining columns, must have pairwise intersection size three. Indeed two rows of weight six at intersection size $a$ have distance $12-2a$, which must equal six. Conversely these support conditions give a sign Hadamard matrix.

Take the first two such rows in order. The four column cells according to membership in neither, just the second, just the first, or both have sizes $2,3,3,3$. Thus column permutations fixing column zero put the two supports into the fixed sets $A=\{0,1,2,3,4,5\}$ and $B=\{0,1,2,6,7,8\}$, with positions here numbered from zero among the eleven columns.

Of $\binom{11}{6}=462$ candidate supports, 82 intersect both $A$ and $B$ in exactly three sites. Append supports from this pool in strictly increasing integer-mask order. At each step retain every larger candidate having intersection three with the new support. Inductively the pool consists of exactly the possible next supports compatible with the whole prefix, including the imposed order. Every unordered completion occurs once, because sorting its supports gives exactly one branch. The node counts at depths zero through nine are

\[
1,\ 82,\ 1296,\ 5616,\ 9072,\ 9072,\ 6048,\ 2592,\ 648,\ 72.
\]

The checker also regenerates a sign matrix at all 72 leaves and checks every row product. It dephases the supplied Paley I matrix and places its first two supports at $A,B$. Applying all $2!(3!)^3=432$ column permutations within the four cells produces exactly the same 72 completions, each six times. Permuting the last nine rows restores arbitrary row order. This proves equivalence of **every** order-12 Hadamard matrix to the pinned representative.

For a further count, undo the choice of the first two supports and the sorting of the last nine. The number of dephased labeled matrices is
\[
 \binom{11}{6}\binom63\binom53\cdot72\cdot9!
 =2\,414\,168\,064\,000=60\,480\cdot11!.
\]
Each has $2^{23}$ sign variants, since simultaneous global negation of both sign vectors is the only redundancy. Consequently the number of labeled sign matrices before dephasing is $20\,251\,509\,535\,014\,912\,000$. Transitivity and orbit–stabilizer show that the signed row and column permutation stabilizer has order
\[
 \frac{(2^{12}12!)^2}{2^{23}\cdot60\,480\cdot11!}=190\,080.
\]
Its projection to the row permutation alone has order at most 95,040 because the two simultaneous global signs have the same projection.

## Invariance and the exact group action

Use permutations as images of old indices. For either marking $J$ and simultaneous permutation $p$ put $J'=pJp^{-1}$. Take $Y_{p(i),p(j)}=r_i s_j X_{ij}$ with arbitrary row and column signs. On a four-set $I$, write $N_J[i',i]=X_{i',Ji}X_{i,Ji}$. Then
\[
 N'_{J'}[p(i'),p(i)] = r_{i'}r_i N_J[i',i].
\]
The column signs cancel separately for each mark. In any chosen local ordering this is conjugation by the same signed permutation $V$ for both marks. Transport each skew generator by $E_b\mapsto V E_b V^T$. This preserves the quaternion identities. The three traces defining $f_J$ are unchanged and the diagonals of $E_b N_J$ are merely permuted, so their Gram matrix $G_J$ is unchanged. Reversing orientation may exchange the two local three-spaces. The test uses their union. Applying the inverse transformation proves equivalence in both directions. Thus the full number of good sets and the number among involution-invariant sets are preserved. The actual index set is carried to $p(I)$. Its position in lexicographic order need not be preserved.

By the classification, write any labeled input as $X_{ij}=r_i s_j H_{p(i),q(j)}$ with $H$ the supplied Paley matrix. Relabel simultaneously by $p$ and discard the signs. The reduced pair is
\[
 X^\pi_{ij}=H_{i,\pi(j)},\qquad
 \pi=q p^{-1},\qquad \sigma'=p\sigma p^{-1}.
\]
In particular, arbitrary column permutations are retained in the enumeration. They are not a symmetry of the marked problem in isolation.

Our generator records $(g,c,r,s)$ satisfy
\[
 H_{g(i),c(j)}=r_i s_j H_{ij}
\]
at all 144 positions. The checker also rejects a corrupted column sign. If $(a,b,x,y)$ is a second lift, composition gives $(ga,cb)$ with signs $r_{a(i)}x_i$ and $s_{b(j)}y_j$. Normalize the signs together to make the first row sign positive. Breadth-first traversal starts at the identity and uses the two lifted generators on the left. Every new lift satisfies the full matrix identity, and each repeated element gives exactly the same normalized lift. There are 95,040 distinct row permutations and 190,080 checked generator transitions. A finite permutation monoid contains the inverse of each generator as a positive power, so this is a subgroup. The independent stabilizer upper bound above shows that it is the full row projection. A certified subgroup would already suffice for coverage.

Under simultaneous relabeling by $g$, the reduced data become
\[
 \big(c\pi g^{-1},\ g\sigma'g^{-1}\big)
\]
up to signs. Indeed $H_{g(i),(c\pi g^{-1})(g(j))}=r_i s_{\pi(j)}H_{i,\pi(j)}$. The update to $\pi$ is a bijection of all $12!$ column permutations. In particular every stabilizer of a representative involution acts on the permutation list by this same rule.

## Involution cover and weighting

Pair the least unpaired index with any other remaining index, and recurse. This enumerates every fixed-point-free involution once, giving $11!!=10\,395$. For each of the five supplied representatives the verifier applies every projected group element directly, checks membership in the generated involution set, checks uniform multiplicity in the image, checks pairwise disjointness, and checks equality of the union to that set.

| Representative index | Orbit size | Stabilizer size |
|---:|---:|---:|
| 0 | 5,940 | 16 |
| 1 | 1,584 | 60 |
| 2 | 1,980 | 48 |
| 3 | 495 | 192 |
| 4 | 396 | 240 |

It follows that $5\cdot12!=2\,395\,008\,000$ reduced pairs cover all labeled inputs, and every reduced pair is itself an admissible input. The minimum and maximum over this list are therefore the actual extrema. This is a surjectivity argument up to the stated invariance. Distinct entries need not be inequivalent.

For uniform statistics over labeled matrices and involutions, assign equal weight to each signed row and column transformation of $H$. Each target matrix receives equal weight by orbit–stabilizer. For fixed $p$, uniform $q$ gives uniform $\pi$, and an independent uniform $\sigma$ gives uniform $\sigma'$. Consequently the five representative histograms require weights equal to the five orbit sizes divided by 10,395. These weights also apply to a fixed initial involution with uniform labeled matrices, since a uniform $p$ makes $p\sigma p^{-1}$ uniform and $q p^{-1}$ remains uniformly distributed conditional on $p$. Equal representative weights describe a different population. Lexicographic first-hit diagnostics describe only the particular traversal.
