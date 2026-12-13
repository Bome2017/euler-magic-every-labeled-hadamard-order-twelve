# Seed recovery, exact classification and limits

## The missing record

The [handoff](../inputs/handoff/codex_audit_phase6ad.md) requests hunt2B with seed 1 and 12 placements per retained row. The [archived stdout](../inputs/logs/A34/hunt2B.log) contains a tally and the first ten uncompressed records, with neither the seed nor the exceptional record. The [stock replay](stock.py) changes only the old absolute path prefixes in temporary copies.

| Run | First printed zero-based row | Unique unresolved cases | Archive comparison |
|---|---:|---:|---|
| [Seed 1](stock1.log) | 1191 | 0 | Different tally and placements |
| [Seed 51](stock51.log) | 694 | 1 | Byte-identical stdout |

The [prefix check](seed.py) uses the first archived conjugator to identify a candidate. It compares random permutations and signs only, without evaluating any new labeling. The accepted [input order](../inputs/previous/rows.tsv) puts the first two full-gradient records at lines 692 and 695. Under the prefix draw hypothesis in the script, among integers 0 through 100 only 51 matches, at slot 8 of line 695. This is a clue, not a uniqueness proof for the original seed. The full comparison authenticates the reconstruction against all preserved evidence.

The path-only reproduction and [guarded capture](replay.py) at seed 51 both give original stdout SHA-256 `973dcd3f83a94c8f3b31765fcaf89497a81f4ca995521bced0ebca441546615a`. No separate archive of the original hidden rows was present in the pinned log. The recovered frame is the unique unresolved case in this reproducible run. We distinguish that from a claim of access to the unprinted original state.

The guarded replay changes a discarded loop variable to retain the slot, instruments the child test without drawing random values, and carries the nonzero-gcd safeguards into temporary legacy helper copies. In particular the simple-spectrum polynomial must be monic of degree eight. The joint and full-locus helpers already use strict gcds in the pinned version. It verifies the same 440 seed rows as the accepted prior audit, in the same order. Of $440\cdot12=5,280$ moved placements, 92 had deficient modular gradient rank and 5,058 obtained a simple-spectrum witness. The [capture](hunt.jsonl) contains **all 130** other placements, including all ten root statuses for each, a representative successful modular root when available and all ten probes for the unique uncompressed failure. It uses zero-based source rows and within-row slots. A record of ten failures alone cannot establish a geometric obstruction.

## Independent geometric checks

[geometry.py](../frame/geometry.py) reconstructs the matrices and works over characteristic zero, using the flags only to compare results. The [per-frame ledger](../frame/geometry.jsonl) retains the same order as the capture. The [summary](../frame/geometry.log) includes the five scalar fixtures and [negative.py](../frame/negative.py) checks the new joint question for the identity controls using the frozen index.

1. **Restrictions.** The rational kernel of the three independent polar rows gives a $12\times9$ tangent basis $T_b$. Three independent vectorized restrictions are equivalent to noncompression. Their ranks are the quotient ranks since $P$ is radical.
2. **Octonion pencil.** For $f=\det(xI-Z_D-t Z_A)$ compute $\gcd(f,\partial_x f)$ in $\mathbb Q[x,t]$ and record the factor. Positive $x$-degree proves a repeated factor over $\mathbb Q(t)$, hence an identically zero discriminant. Homogeneity includes the missing projective point. All 130 passed this independent identity check. The five scalar controls have direct characteristic-zero simple spectrum at $[1:-28]$. These results do not follow from three failed random probes. By the accepted spectral argument (private research repository, commit `85cd6a0`, `phase6ac-audit/proofs/spectrum.md`), the 130 are outside Theorem 34.1.
3. **Disjoint test line.** Write $G=F_0,D=F_D+8G,A=F_A+8G$, and $W=D-28A$. Consider the line $W-zG$ with invertible point at infinity $G$. If its full rank drops to at most eight, $z$ is an eigenvalue of $GW$ of geometric and therefore algebraic multiplicity at least four. Starting from the monic characteristic polynomial, apply $h\gets\gcd(h,h')$ three times. This reduces every multiplicity by three, dropping nonpositive multiplicities. A constant final polynomial proves a disjoint section, hence finiteness of both loci. Every nonconstant result in the checked runs is a power of one rational linear factor. At that unique candidate the full and restricted ranks are checked directly. If the restricted rank exceeds four, the section is disjoint from $\mathcal B$ and proves its finiteness. No diagonalizability hypothesis is needed.
4. **Actual curves.** In the nonconstant case let $z$ be that root and $m=-z/27$. The line $b(D-mG)+c(A-mG)$ contains $W-zG$ at $[1:-28]$. Verify its independent generators. Let $r,s$ be the full and restricted ranks there. At $[0:1]$ and $[1:i]$ for $0\le i\le8$, exact ranks are at most $r,s$ respectively. All larger-rank tests therefore vanish on the entire line. Indeed minors of sizes $r+1,s+1$ have degree at most nine and ten projective zeros. Since the section realizes the bounds these are the generic ranks on the line. This proves a curve in $X_8$ when $r\le8$ and in $\mathcal B$ as well when $s\le4$. We make no general claim that the line exhausts either locus. For item 141 there is a [separate proof of equality](../frame/README.md).
5. **Rational root witnesses.** For each of the 111 successes lift the first successful modular vector by solving the tangent equations at a unit three-column minor, clearing the denominator and dividing by the content. With any nonzero evaluation pivot, eliminate its value from the other forms. Over $\mathbb Q$ check polar ranks four and five and rank two for the two vectorized restrictions to their common eight-dimensional kernel $S$. The exact vector appears in the ledger. The accepted root criterion (private research repository, commit `ccf8fc9`, `phase6ab-audit/proofs/root.md`) then supplies a regular flag. The other nineteen failures have independent proofs, eighteen by compression and one by the low-rank pencil.

### The seventeen comparison cases

All have $\Delta\equiv0$, a line in $X_8$, a disjoint section for $\mathcal B$, noncompression, and a checked rational root. Their line data are as follows. The block ranks and $\ell=\dim\Lambda_K$ in this table are evaluated at the selected section point. The total and restricted ranks have been certified generically on the exhibited line.

| Count | Shift $m$ | Quaternion rank | Octonion rank | Total | Restricted | $\ell$ |
|---:|---:|---:|---:|---:|---:|---:|
| 15 | 0 | 0 | 8 | 8 | 5 | 2 |
| 1 | 4 | 2 | 6 | 8 | 5 | 2 |
| 1 | 0 | 4 | 4 | 8 | 6 | 1 |

All seventeen therefore distinguish Theorem B from Theorems 33.2 and 34.1. The [dimension argument](../proofs/restricted.md) verifies that every frame meeting the hypotheses of Theorem B meets those of 33.3 on **every** geometric curve component, including any not exhibited by the line test.

### Other controls

The [negative replay](negB.log) matches the 126,784 frozen exceptions. Among 2,456 compressed rows, 5,592 probes failed four-row rank and 1,776 failed transversality. There were no failed pivot evaluations. All 48 probes on the sixteen uncompressed rows passed the first two conditions and failed the third. The [exact joint check](../frame/negative.log) inherits finite $X_8$ for 904 rows and tests only the remaining 196 distinct full-gradient triples. It confirms 496 additional compressed rows with finite $\mathcal B$, 1,056 compressed rows with an actual joint line, and sixteen uncompressed rows with an actual joint line. These use frozen inputs, without enumerating new permutations.

The [scalar replay](scalarB.log) matches all five archived fixtures and gives 100 positive probes. Each fixture has a line in $X_8$, finite $\mathcal B$, independent restrictions, and a simple-spectrum witness. The [gcd controls](controls.log) reject the all-zero and common-root cases, and accept zero followed by a nonzero constant. The logs of the other scan drivers are included for provenance only. No inference about unexamined negative outputs or new orders is made.
