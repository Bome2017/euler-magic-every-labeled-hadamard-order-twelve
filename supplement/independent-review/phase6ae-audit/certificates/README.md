# Verification record · Items 145–148

The standalone audit uses the archived rows and the two earlier verification records. It never calls either hunt driver. [replay.py](replay.py) copies just the dependencies needed by the requested controls to a temporary directory and relocates the legacy path prefixes. The only input adjustment is the documented escape row-list correction below. The historical inputs remain byte-identical.

## 145 · Rank-four witnesses

The [witness_all replay](witness_all.log) uses the 33 existing capture files, named as in the original output, in numerical order. The driver selects only the fifteen stored noncompressed records with zero successes. All fifteen output rows match the archive. That calculation checks a point. It cannot alone establish the rank upper bound for every member of the line. The [separate exact verifier](../witnesses/README.md) proves the line ranks, verifies all point identities over the rationals before any integer conversion, and distinguishes the 15 placements from the earlier seed-51 case. This also avoids relying on the upstream subprocess wrapper, which does not propagate a child exit code.

## 146 · Guard and lifting audit

Fix a rational frame integral at $p=1{,}000{,}003$. The application here uses signed permutations. The two mark forms and the norm form are computed from integer multiplication matrices. A nonzero maximal minor of the three polar rows at $P$ over the residue field gives a unit pivot chart over the local rationals. Solving with identity free coordinates produces a nine-column tangent basis reducing to a modular kernel basis. Any modular basis change lifts by a matrix with unit determinant. Since $P$ lies in the radical of every restriction, the ranks of the $9\times9$ restrictions and the $8\times8$ quotient matrices agree. A unit three-column minor of the vectorized symmetric restrictions certifies noncompression. A rank loss modulo $p$ alone does not prove compression over $\mathbb Q$.

The [R2fin implementation](../inputs/scripts/A35/thmC.py) uses the [guarded primitives](../inputs/scripts/A34/thmB.py).

1. Independent modular coefficient vectors specify a genuine projective line in the parameter plane and lift to independent integral representatives. The restriction is taken with the same coefficients throughout.
2. For the affine pencil $S_1+tS_2$ each random $3\times3$ determinant is a constant linear combination of actual three-minors by Cauchy–Binet. Four distinct evaluation points interpolate a polynomial of degree at most three. Rank at most two forces every projected determinant to vanish.
3. The algorithm ignores zero polynomials, rejects an empty nonzero list, and requires trimmed gcd length **exactly one**. Early termination at a unit is valid. The second endpoint must separately have restricted rank greater than two. These tests exclude all geometric points on the modular line, including infinity.
4. A geometric characteristic-zero intersection on the lifted line would be defined over a number field. Scale its coordinates at a prime over $p$ so they are integral and at least one is a unit. Its minors would still vanish after reduction, a contradiction. Since every projective plane curve meets every line geometrically, an empty line section proves finiteness.

A negative outcome remains inconclusive. In particular the last comment in the header of thmC.py should not be read as a two-way algorithm. [controls.py](controls.py) verifies endpoint redraws, a bad infinity point, all-zero projections, nonzero constants and common roots. Its synthetic pencil $aI_9+b\,\mathrm{diag}(1,\ldots,9)$ has just one rank-at-most-two parameter $[0:0:1]$, yet three tested lines through that point all fail the certificate.

### Exact counterpart

In [exq.py](../inputs/scripts/A35/exq.py) the gcd of the nonzero projected minors is an **upper bound under divisibility** on the common factor of the actual minors. A nonzero constant proves finiteness. A nonconstant projected gcd alone need not be a true component. A factor over an algebraic extension shared by all rational minors would bring along its conjugates, so a unit over $\mathbb Q$ suffices geometrically. A nonzero integer such as 2, 4 or 16 is a unit here. An all-zero family is inconclusive.

The [exact22 replay](exact22_s3.log) reproduces all 36 raw records, including their integer content. [exact.py](exact.py) verifies the claims independently as follows.

* Rebuild all $107$ stored noncompressed seed-3 frames over $\mathbb Z$ using oriented multiplication triples. Match their labelings to the frozen exception rows. Compute the rank and tangent restrictions over $\mathbb Q$. For the octonion blocks compute the monic characteristic polynomial of $Z_D+tZ_A$ and its gcd with its derivative in the eigenvalue variable. A common factor of positive eigenvalue degree proves an identically zero binary discriminant, independently of earlier unsuccessful modular probes.
* Put $G=F_0$, $D=F_D+8G$, $A=F_A+8G$. On the section $D-28A+tG$ use actual restricted three-minors and the separate endpoint $G$ to prove $R_2$ finite whenever the gcd is a unit. The test includes nonprincipal minors. On archived row 66325, principal three-minors alone have an extra common zero despite rank six at that point. This is another reason to distinguish a failed certificate from a component.
* Independently test the full and restricted ranks for $\mathcal B$. On $W-zG$ with $W=D-28A$, full corank at least four requires an eigenvalue of $GW$ of multiplicity at least four. Three iterations of $f\mapsto\gcd(f,f')$ on its characteristic polynomial leave exactly the candidate factors. Here the resulting polynomial is either constant or supported at a single rational root, checked directly. When the section misses $\mathcal B$, finiteness follows. Otherwise verify a whole joint line by the next step.
* For each of the 36 remaining placements, evaluate $D+tA$ and its restriction at $m+1$ distinct parameters for a matrix of size $m$. If the maximum rank seen is $r$, every $(r+1)$-minor vanishes identically because its degree is at most $m$. Thus this is the generic rank on the whole line, also controlling infinity. All 36 have generic full rank at most eight and restricted rank at most four, proving that $h=a-8(b+c)=0$ is a joint line. Fourteen have generic restricted rank two, so Lemma 36.1 gives exactly this line for $R_2$. For the other 22, a separate disjoint section proves $R_2$ finite.
* For each restricted size-$k$ minor, rank $s$ on the line forces divisibility by $h^{\max(0,k-s)}$ by expanding multilinearly in $h$. The archived projected gcds, normalized to monic, attain precisely these powers for $k=3,5$. Combining the lower and upper divisibility bounds authenticates the common factors. The rank-eight evaluation recorded by ana.py proves generic rank eight because $P$ always lies in the radical.

| Seed 3, among the 36 joint lines | Generic restricted rank | Count |
|---|---:|---:|
| Full rank 4 | 2 | 1 |
| Full rank 5 | 2 | 1 |
| Full rank 6 | 2 | 12 |
| Full rank 6 | 3 | 8 |
| Full rank 6 | 4 | 8 |
| Full rank 7 | 4 | 3 |
| Full rank 8 | 4 | 3 |

The [per-frame ledger](seed3.jsonl) keeps the source row and within-file position because a label can occur repeatedly. The [independent result](independent.log) confirms 71 finite joint loci and 22 additional finite $R_2$ loci. All 93 qualify for Theorem C. The stored direct counts of ten for the thirteen other successes are observations from the original log. In replay mode [testC.py](../inputs/scripts/A35/testC.py) reads those fields without regenerating the ten discarded root probes. They should remain attributed to that experiment. The one rank-four failure is proved separately.

### Other controls

* [Identity](negC.log) uses the 126,784 frozen rows, not a census of all reduced inputs. The gradient filter excludes 124,312 and the compression filter excludes 2,456. The remaining sixteen all miss a finite-$R_2$ certificate and have no success in three probes. Exact failure follows from the rank-four argument. The preceding counts reuse the previously accepted classification.
* [Scalar](scalarC.log) matches the five positives. Passive recording in [controls.log](controls.log) verifies 20/20 direct passes for each. The exact verifier also certifies finite $R_2$ for all five.
* [Replay 3](replayC3.log) reads the existing seed-3 file. For all three testC modes the wrapper fixes the separate test RNG argument to 3. The original aggregate logs do not record that argument. Agreement proves reproducibility of the reported counts, not uniqueness of unrecorded random draws.

## 147 · Recovery supersedes the obsolete handoff instruction

The static source comparison checks that the two altered executable lines retain the identical direct call and random consumption. One retains its count before applying the threshold. The other changes the information appended for already computed records. The 33 archived summary counts match the existing files, omit seed 51 and do not match the original target tally. Those misses cannot establish loss of the frame.

The [accepted seed-51 output](../inputs/previous/stock51.log) records the SHA-256 of the archived hunt2B output. [Seed 1](../inputs/previous/stock1.log) differed. The [accepted target](../inputs/previous/unresolved.json) is row 73493 zero-based, line 73494, slot 9 and capture index 110. The artifact digest and prior record were checked without redoing the seed search. The different seed-21 placement at the same source row is not this conjugator.

## 148 · Experimental frame escape and a reproduction defect

The pinned [ident16.log](../inputs/logs/A35/ident16.log) has sixteen JSON records, then a count sentinel, then a JSON correction for row 78021. Its original gcd was printed as twice the same linear factor. The pinned [escape.py](../inputs/scripts/A35/escape.py) selects every line starting with a brace. A path-only replay therefore processed row 78021 twice and ran 24 unintended extra trials, producing 204+204. The [initial difference](escape-initial.diff) records that error. Those trailing trials are excluded from the evidence. No further duplicate was run.

Use the sixteen data records **before** the count sentinel and require distinct row IDs. [replay.py](replay.py) does this only in an isolated temporary copy, verifies the erratum, and compares the row order with the archive. The [corrected output](escape.log) matches the requested log byte for byte. [escape_capture.py](escape_capture.py) separately checks the IDs against the accepted prior audit, consumes no additional random draws in its hooks, and preserves each signed permutation, first successful probe and simple-spectrum direction in [escape.jsonl](escape.jsonl).

For every recorded placement the independent checker reconstructs the signed matrices, verifies the modular digest, and checks gradient rank, noncompression, finite $R_2$ and a simple characteristic polynomial over characteristic zero. To verify direct success it lifts the stored vector's free tangent coordinates in a unit pivot chart, clears denominators and checks ranks four and five and child span dimension two over the rationals. Both types give **192/192**, hence **384/384** total. The selected placements are an experiment. This is not an all-frames, all-labelings or orientation-coverage result.
