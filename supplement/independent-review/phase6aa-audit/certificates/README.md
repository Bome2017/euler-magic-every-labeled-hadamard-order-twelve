# Item 119 · stored certificates and direct bounded replay

**Evidence boundary.** The source commit contains [a sample of 120 files](../inputs/logs/A30/ex12_certificates_sample.tar.xz), exactly 100 lines per file. All **12,000** stored rows pass independent validation. The [batch verification log](../inputs/logs/A30/ex12_verify_certificates.log) sums to **150,783** successes. Its five subtotals alone do not identify individual files or prove that the inputs were disjoint. The remaining **138,783** text records are absent from the pinned archive. This check concerns evidence for individual supplied choices. The independent exhaustive argument in the parent audit is separate.

## Replay

From the parent audit root with Python 3.10+, Bash, diff, and Clang or GCC with C11, C++17 and undefined-behavior sanitizer support, run

~~~sh
set -euo pipefail
python3 -I -B certificates/check.py | diff -u certificates/check.log -
JOBS=2 python3 -I -B certificates/prefix.py | diff -u certificates/prefix.log -
python3 -I -B certificates/source.py | diff -u certificates/source.log -
~~~

The third check also requires NumPy. Generated executables and adapted source copies are temporary. On the audit host the commands took approximately 3, 6 and 9 seconds. [The Python front end](check.py) and [C++ proof checker](checker.cpp) are independent of the upstream arithmetic routines. The [source comparison](source.py) relocates only two import paths in temporary copies of the supplied programs, invokes the original Python certificate checker on all 120 sample files, and requires exactly 12,000 successful validations with no truncation messages. See [check.log](check.log) and [source.log](source.log).

If the complete original or deterministically regenerated files become available, place all 120 text files under a flat directory named by FULL_DIR and use

~~~sh
python3 -I -B certificates/check.py --full "$FULL_DIR"
~~~

The optional mode expects exact stored prefixes, all 126,784 explicit fallback rows by job, 23,999 implicit identity rows, disjoint case keys and exact stride coverage including the single expected fallback slot. This is an additional test, not a report that the unarchived rows were replayed.

## Log reconciliation and parse checks

The [job list](../inputs/scripts/A30/jobs.txt) is exactly the ordered product of five involution indices with the twelve possible first column images. Parsing the [full log](../inputs/logs/A30/ex12flag.log) gives exactly one line for each job and $11!=39,916,800$ reported visits per line. The 60-line totals are

| Event | Count |
|---|---:|
| Visits | 2,395,008,000 |
| Nonregular | 0 |
| First attempt pass | 2,394,876,433 |
| After retry | 131,567 |
| Of these, on a later frame | 126,784 |
| Final failure | 0 |

Failed attempts in code order total 124,320 at the base gradient rank, 2,420 at the first pivot, 14,912 at rank four, 7,099 at root transversality, 0 at the child evaluation, 128 at the leaf differential and 0 at its transverse row. Attempts and labelings are different units. A later-frame success does not show no flag existed on the initial frame. The five Python verification batch counts are 102,815, 5,600, 9,801, 19,122 and 13,445.

Each text row must have all fields, exact names and dimensions, canonical decimal entries, a final line feed, permutations of $0,\ldots,11$, signs in $\{-1,1\}$, and residues in $[0,p-1]$. The filename supplies the involution and first image in both formats. The implicit format also repeats the two job indices in the record. Each permutation starts at its stated first image. Its zero-based job rank is the Lehmer rank of its last eleven entries. Within each file these ranks must increase strictly. Explicit-frame and implicit-frame rows have disjoint indices in the archived sample. Every implicit sample file covers exactly zero-based ranks $0,100000,\ldots,9900000$.

The C writer increments its counter before testing the remainder against one. A stride of 100,000 therefore corresponds to zero-based ranks divisible by 100,000, including zero. There are 400 such slots per job and 24,000 overall. The upstream C default stride is ten million, so the intended stride must be supplied explicitly. The observed rows agree with 100,000. The C writer checks only the two endpoints and their signs for the implicit-identity output. An explicit fallback meeting that partial guard at a stride slot could in principle also be printed without its frame. The independent parser checks disjointness and treats implicit rows as identity witnesses, verifying them at that actual frame. The full-mode check would reject any overlap or unexplained hole. The upstream Python checker accepts a truncated final line by skipping it and does not enforce job positions or column and frame permutations. The stricter checks here reject malformed data. No such error was found in the 12,000 complete rows.

## Independent modular mathematics

The checker proves primality of $p=1000003$ by trial division. It checks $HH^T=12I$, all entries $\pm1$, and all five involutions. The input hashes are checked against the earlier representative and involutions. It recomputes ambient regularity from two-coordinate minors of the two alternating marking gradients divided by two. The entries of each half-gradient are $0,\pm1$, so exact integer comparison suffices.

For $X_{ij}=H_{i,\pi(j)}$, let $C e_r=s_r e_{c_r}$ be the frame. In the block of local row $r$ put $o=0$ or 4, and let $b$ be the zero-based multiplier index inside that block. For mark $J$, the design matrix in **frame-row order** has
\[
 D_J[r,o+b]=s_r s_{o+j}\epsilon(b,j)\,X_{c_{o+j},J(c_r)},\qquad j=(r-o)\mathbin{\mathrm{xor}} b.
\]
The other block contributes zero in this row. The signed basis product is $\epsilon(b,j)e_{b\mathbin{\mathrm{xor}}j}$ from the oriented triples 123, 145, 176, 246, 257, 347, 365, with the first triple alone for quaternions. This expands the two signed coordinate changes in the matrix expression for the family. It avoids the recursive Cayley–Dickson products of the source code. Changing row order leaves the quadratic form unchanged. The design matrix at $P=e_0+e_4$ must reproduce each marked cell, checked exactly. The checker does not build a matrix pencil. It applies
\[
 M_J x=D_J^T(D_Jx)-12\operatorname{diag}(I_4,0_8)x,\quad
 M_0x=\operatorname{diag}(I_4,-I_8)x
\]
only at $x=P,v,w$. These are the rows needed for the certificates.

The checker verifies the common center, rank three, root tangency and nonsingular supplied basis change $R$. Write its changed forms as $G,F_1,F_2$ and put $g=G(v)\ne0$. The code uses $H_i=g F_i-F_i(v)G$ to avoid division. This scales both source child forms by the same nonzero field element. For $T_1=[(H_1)_P;(H_2)_P;(H_1)_v;(H_2)_v]$, the checker verifies rank four, $T_1 w=0$, and $G_P(w)\ne0$. Let $h_i=H_i(w)$, $J=h_2H_1-h_1H_2$ and $G_1=a_1H_1+a_2H_2$. Require $G_1(w)\ne0$ and $J(w)=0$. The two resulting forms are independent since their two-by-two determinant is a sign times $G_1(w)$. The checker verifies ranks three, four and five on successively adjoining $J_v,J_w,(G_1)_v$ to $[(H_1)_P;(H_2)_P]$. It also checks rank five directly on $[T_1;J_w]$. Each elimination step replaces a row by a nonzero pivot times that row minus a multiple of the pivot row, without inversions. All products are reduced between contractions. Bounds $12p^2$ for residue dot products and $3p^2$ for changes of basis, with reduced cofactors before the three-by-three determinant expansion, are well within signed 64-bit capacity. The verifier runs with undefined-behavior sanitization enabled.

The [independent replay](check.log) validates 6,000 implicit identities and 6,000 explicit signed frames. Of the explicit frames 3,014 have positive and 2,986 negative determinant. This distribution across the sample gives no two-component assertion for a single labeling. Checking the **identity** instead at those fallback inputs gives gradient ranks one, two and three in 1, 5,724 and 275 cases respectively. For example, line 88 of fallback_s2_f7.txt has
\[
 \pi=(7,0,2,4,8,10,5,3,11,6,1,9).
\]
At identity both marked polar rows equal $-8$ times the norm row, verified modulo $p$ and hence over the integers by the small entries in the original forms. The ambient labeling remains regular and the supplied different frame succeeds. This is compatible with the smaller 200-input diagnostic in note 32. Negative controls alter row structure, indices, stride, signs, permutations, residue range, rank of $R$, a tangent coordinate, child pivot and transversality.

## Direct source prefixes

[The bounded driver](prefix.py) checks the hash of [ex12flag.c](../inputs/scripts/A30/ex12flag.c) and injects only a permutation-position assertion and an exit after 10,001 completed inputs in a scratch copy. It preserves seeds, frame selection, arithmetic, iteration, outputs and the explicit 100,000 stride. It checks each permutation's first image, all twelve images, and its lexicographic job rank via an independent forward mixed-radix recurrence. It compares every emitted certificate byte for byte with the corresponding stored prefix, verifies the next archived permutation lies beyond the bound for shorter generated prefixes, and checks the per-job stage tuple against the corresponding full log.

[All 60 bounded jobs](prefix.log) pass under undefined-behavior sanitization. Among 600,060 visits there were 600,000 first-attempt successes and 60 successes after retry, of which 58 used another frame. Failed attempts comprised 58 gradient-rank failures and two missing root transversality pairings. Both nonregular and terminal failure counts are zero. Every one of the 60 implicit rows and 58 explicit rows generated agrees with the archive. These 118 rows are already included in the 12,000 replayed certificates.

## Fresh explicit flags at the complete set of expected positions

The independent [census](../census/README.md) and [exact rejection proof](../controls/README.md) identify **all** 126,784 inputs with no successful regular flag at the identity frame. Their positions agree with every per-job fallback count. In each job the first 100 such positions equal the stored fallback positions. The full list intersects the 24,000 stride slots exactly once, at involution 0, first image 6 and zero-based job rank 31,600,000. This recovers the expected positions of all 150,783 records. The other 23,999 stride slots admit identity flags. These conclusions do not require reconstructing the original random stream.

~~~sh
python3 -I -B certificates/targeted.py | diff -u certificates/targeted.log -
~~~

The [targeted driver](targeted.py) unpacks each position independently by Lehmer unranking. The [constructor](targeted.c) reuses the original C flag routines at 1,000,003 with a fresh deterministic per-input seed, retaining the identity frame on stride-only inputs and allowing signed replacements for the other inputs. It emits full modular $v,w,R,a$ choices. The driver checks record keys and replays each through the independent polar-action verifier. The [new record](targeted.log) contains a hash of the regenerated rows. Both programs use undefined-behavior sanitization. Intermediate text streams are temporary. These are **new witnesses** for all requested positions. Their success does not authenticate the 138,783 historical rows missing from the pinned archive.

## Reading the upstream arithmetic

The original code is called only with well-formed arrays and indices. In the 12-column row reduction the six-row buffer suffices since at most five rows are passed. Each pivot is nonzero by construction and ordinary Fermat inversion works at the checked prime. The kernel builder takes one free column at a time, setting pivot entries to the negatives from reduced row echelon form. All entries passed to elimination have already been reduced. The recursive basis construction has only signed unit products at the leaf and the marked Gram entries have absolute value at most 12 before modular conversion. At $p=1,000,003$ even the changed basis, determinant after reducing cofactors, row dot products and polar contractions have signed 64-bit margins. A length-12 unreduced dot product of residues is below $12p^2$. The unsigned generator's wraparound is intentional. The two root correction ratios use nonzero pivot inverses. The child pivot is drawn only after confirming that its two values are not both zero. Failed trial counts need not count distinct inputs. The C implementation has no sixth independent final row. The leaf check uses four rows followed by a fifth.

The permutation logic starts with each fixed first image and the remaining eleven images sorted. The rightmost ascent, swap with the rightmost larger element and reversal of the suffix give the lexicographic successor, leaving the first position fixed. A decreasing suffix has no successor. These steps enumerate exactly $11!$ cases per job. The C source opens files by relative name and does not embed their digests. The available A28 inputs, direct prefix reproduction, position matching and exact replay of archived witnesses give strong correspondence to the intended files. The exact historical runtime file bytes are not attested independently by the stdout alone.
