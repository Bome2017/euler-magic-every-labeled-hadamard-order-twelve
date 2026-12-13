# Item 119 • Exhaustive order-12 root audit

**Result.** Two complete runs of [independent.cpp](independent.cpp) cover the same 2,395,008,000 reduced inputs. Each verifies ambient regularity and an integral signed-permutation frame with a modularly successful regular flag in **each** determinant component. The proof uses shared tests with exact coverage counts. It does not replay the original random stream over all permutations. The [summary](summary.log) and per-job logs specify which calculations were shared.

## 1. Label reduction and transport

The [previous reduction](../group/README.md) is included with its checker and was replayed here. The Paley matrix, involutions and representative metadata in [A28](../inputs/scripts/A28/) are byte-identical to the prior check. The classification dephases the sign matrix and normalizes the first two six-element supports. The 72 unordered completions are a single orbit under the 432 within-cell column permutations. The signed monomial lifts of two generators give 95,040 row permutations. Their conjugation orbits of sizes 5,940, 1,584, 1,980, 495 and 396 exhaust the 10,395 fixed-point-free involutions. The earlier good-four-set argument is not used to assert existence of a flag.

Let $B(x)$ denote the fixed paired multiplication blocks and $Y_{X,C}(x)=CB(x)C^tX$. Given signs $D_1,D_2$ and permutation matrix $R$ carrying a coordinate $i$ to $\rho(i)$, set
\[
 X'=R D_1 X D_2 R^t,\quad C'=R D_1 C,\quad
 \sigma'=\rho\sigma\rho^{-1}.
\]
Then $Y_{X',C'}=R D_1 Y_{X,C}D_2R^t$. The two marked square sums are unchanged as polynomials in $x$. The norm equation is independent of $X,C$. The parameter center, the three quadratic matrices, every flag test and its successful choices are transported unchanged. Cell squares are permuted, preserving separation. On matrix velocities, conjugating the skew variable by $RD_1$ is invertible and preserves the rank of the two ambient marking differentials. The map on components multiplies the determinant sign by $\det(RD_1)$. It may exchange them. Transport of a single success proves existence in at least one component. Transport of a pair of opposite successes proves both.

As in the group check, writing the labeled input as $r_i s_j H_{p(i),q(j)}$ leaves all column permutations $\pi=q p^{-1}$ after a simultaneous relabeling. A lifted row symmetry $(g,c)$ changes $\pi$ to $c\pi g^{-1}$ and conjugates the involution by $g$. Thus for each of the five representatives every column permutation must be accounted for. Inequivalence of enumerated pairs is immaterial.

## 2. The shared eight-coordinate test

For each of the **actual five** involutions, the first four and last eight positions are separately stable. This is verified before traversal. Use the two initial frames $I$ and $R_0=\operatorname{diag}(-1,1,\ldots,1)$ negating one quaternion coordinate. At either frame, the marked quadratic matrices split into a four-block and an eight-block. In each supported block the marked row has a single sign as coefficient of each of its multiplication variables. Thus each raw Gram diagonal is its block size. After subtracting $12\|q\|^2$, the diagonal entries are $-8$ in the quaternion block and $8$ in the octonion block. The norm difference $G$ has the opposite block signs and unit diagonal magnitudes.

For $U=0^4\oplus k^8$ the following data are **identical** for every ordering of the complementary four columns and both initial frames, once the ordered last eight images have been fixed.

* $M|_U$ for each of the three forms $M$.
* $M_P|_U$, where the center remains $P=(1,0,0,0,1,0,\ldots,0)$. The restrictions of these rows depend only on the octonion block because the cross blocks vanish.

Only the velocity and row tests are restricted. Replacing the actual center by a center of a smaller quadratic system would be unjustified.

Choose $v\in U$ killing the three restricted center rows and having $G(v)\ne0$. Compute the corrected $H_i$ and $T_1$ of [Criterion 32.3](../proofs/criterion.md). If the four rows restricted to $U$ have rank four then they have full rank on the ambient space. Moreover $S_U=\ker(T_1|_U)=S\cap U$ is contained in $S$. If $G_P$ is nonzero on $S_U$ then it is nonzero on $S$. Independence of $H_1,H_2$ as quadrics on $S_U$ implies independence on $S$. Likewise independent restricted center rows imply actual regularity. Thus success on these eight variables gives a valid full root at all 24 prefixes, in both signs. Failure of this sufficient shortcut leads to a full twelve-variable test.

This argument supplies an actual second-component check for the shared cases. The quaternion reflection alone centralizes only the supported octonion generators. For the remaining cases both full frames are tested separately. We do not identify their full pencils.

## 3. Bijection with all column permutations

For each involution choose the four images taken at positions 0 through 3 as a four-subset of the twelve columns. The mask loop covers exactly 495 subsets. Sort the complement and iterate all $8!=40,320$ orders. Independently iterate all $4!=24$ orders of the prefix. The inverse decomposition reads off the first four images as an unordered set and retains the two within-block orders. Consequently the map is bijective, without any probabilistic coverage step.

The ambient gradients are the skew parts of the two sign-normalized marks. For each edge $i>j$, the row for mark $J$ has entry
\[
 H_{j,\pi(Ji)}H_{i,\pi(Ji)}-H_{i,\pi(Jj)}H_{j,\pi(Jj)}.
\]
The two-row Gram determinant is a sum of squared two-column minors. Already on the 28 edges within the final eight positions this determinant was positive for **all 99,792,000 suffix cases**, in both runs. The computation uses exact integers. This implies rank two on all 66 edges. Since the five involutions preserve the blocks, these entries depend only on the suffix. If the restricted test failed, the full code would compute the determinant with all 66 edges for each prefix.

A joint success of the restricted regularity and flag tests contributes exactly six permutations to each of the four first-image jobs, accounting for the other $3!$ prefix orders. After the suffix permutation iteration step the first four positions stay sorted, so these are precisely the four prefix images. Whenever necessary the 24 cases are resolved explicitly. Each of the 60 counters must reach exactly $11!=39,916,800$ and agree with the positive and negative component totals separately.

## 4. Frame formula and arithmetic

Write $Ce_i=s_i e_{\tau(i)}$ for the tested signed permutation. In a block starting at $o$, with local row $i$ and variable $b$, put $j=i\mathbin{\mathrm{xor}} b$. The multiplication sign $\epsilon(b,j)$ is taken from the oriented Fano triples, using just 123 on the quaternion coordinates. The marked row entry in frame order is
\[
 s_{o+i}s_{o+j}\epsilon(b,j)H_{\tau(o+j),\,\pi(J(\tau(o+i)))}.
\]
The common output sign cancels in each outer product. The function block computes both strict triangles of data, one upper triangle per marking. The function tail adds the same row contributions precomputed for each pair of selected columns. On the first and every 2,048th subsequent suffix in each subset it checks agreement with the plain evaluation of both initial frames.

The three forms are reconstructed from the two off-diagonal lists and fixed diagonals. The computational order for a full root is octonion then quaternion, with the center permuted accordingly. Elimination works by forward pivots normalized over the prime field, then back substitution in reverse pivot order. An unused earlier column has zeros in every later row when skipped. A full-row-rank matrix therefore yields all kernel basis elements by assigning independent unit free coordinates.

* The initial tangent is solved with a deterministic list of free coordinates. The fixed pivot is $G=F_0$. The two corrected forms are $H_i=M_i-(M_i(v)/G(v))G$. No arbitrary basis change is necessary to certify a positive result.
* The tester requires independence of the three center rows and all four child rows. On a basis of the child kernel it checks for a nonzero $G_P$ value. It considers pairs of entries of the two restricted symmetric matrices, including their off-diagonal entries. A single nonzero two-by-two minor proves rank two. The first nonzero pair can be retained because the target of the entries has dimension two. Calculations stop as soon as both witnesses exist.
* The attempt budget is three restricted roots, eight full roots at either first frame and four per additional frame. A different signed permutation is chosen only for an unresolved component of that particular input. The prescribed determinant is imposed by the last free sign and checked against the permutation parity. At most two additional frames were used in either component. A failure after the budget would be recorded and abort the run. No negative conclusion is drawn from a retry limit.

Primality is checked by trial division. All inverse-table entries satisfy the modular inverse identity. Each raw off-diagonal sum is between $-8$ and 8. Residue dot products and triangular solves use at most $12(p-1)^2$ in absolute value, below $2^{31}-1$ at both primes. Rank minors use at most twice a squared residue. The ambient edge sums are bounded by 264. Counts are 64-bit. The only intended wraparound is unsigned mixing for deterministic candidate selection and indexing. No acceptance depends on randomness. An equality check of the entire cached key is required. The second run uses undefined-behavior sanitization, a different prime and neither result cache.

[Crosscheck.py](crosscheck.py) feeds the C++ velocities and form matrices into the pinned Python implementation with its original Cayley–Dickson basis. It compares all matrix entries, the center, tangency, restricted positive implications and full root verdicts on 3,564 cases. These include all 2,472 gradient-rank-three identity exceptions, examples of both orientations, and failures of each post-pivot condition. It also transports all twelve basis outputs and the three quadratic matrices under 115 nontrivial signed relabelings. See the [log](crosscheck.log). The general argument for transport is the identity above.

## 5. Results and exact reuse

| Involution | Suffix cases passing directly | Positive first frame changed | Negative first frame changed |
|---:|---:|---:|---:|
| 0 | 19,946,616 | 55,800 | 56,220 |
| 1 | 19,953,382 | 16,648 | 17,652 |
| 2 | 19,953,502 | 15,968 | 16,340 |
| 3 | 19,952,890 | 22,392 | 21,796 |
| 4 | 19,953,572 | 15,976 | 15,652 |
| Total | 99,759,962 | 126,784 | 127,660 |

The restricted successes account for **2,394,239,088** reduced inputs. That leaves **768,912** full tests per orientation before caching. The positive frame succeeds at 2,394,881,216 inputs, the negative at 2,394,880,340. Every remaining case succeeds at a replacement of the specified determinant. Hence each component has 2,395,008,000 successes with zero unverified cases. These are counts on the reduced list. They are not frequencies over uniformly random labeled matrices.

The first run uses a 65,536-slot direct-mapped result cache on the 56 signed entries specifying the two octonion triangles. A collision with different keys forces a full computation. Only 117,093 of 99,792,000 suffix requests hit that cache. The decisive reuse comes from sharing the restricted success over 24 prefixes. Among the remaining prefixes the exact full form triples are shared only when the entire quaternion pair agrees with an earlier prefix of the same subset, suffix and orientation. This saves 297,690 positive and 296,266 negative tests, leaving 471,222 and 472,646 respectively. The 159,304,320 equality opportunities per involution and orientation include prefixes where no full computation was needed. They are not an additional saving. Unrelated triples were never equated on the basis of a modular invariant or a hash. In the exact obstruction step 608 distinct full triples cover 2,472 rank-three exceptions.

The [exception list](exceptions.txt.xz) is the ASCII-byte-sorted sequence of lines containing the zero-based involution index followed by all twelve images, separated by single spaces. Both primes yielded the identical list of 126,784 exceptions at $I$. [Exact rejection proofs](../controls/README.md) show that every one of these fails to admit a regular full flag at $I$ even in characteristic zero. This is why the identity change count can be treated as exact for the regular full flag problem. For the negative first frame only the positive successes and the number of frame changes made by this implementation are asserted.

## Replay

From the audit root run the following commands. The first two use existing results. The third redoes both entire censuses with two low-priority workers, checks every output against the [first](results/0.log) and [second](second/0.log) records and compares both complete lists of exceptions.

~~~sh
set -euo pipefail
python3 -I -B census/summary.py | diff -u census/summary.log -
python3 -I -B census/crosscheck.py | diff -u census/crosscheck.log -
bash census/replay.sh
~~~
