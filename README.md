# Rational Separating Curves at Every Labeled Order-Twelve Hadamard Matrix and Low-Rank Obstructions to Polar Descent

**Sanjit Singh Mehat** · Independent Researcher · December 2026
Research preprint with a computer-assisted proof · Archival release v1.0.0

[Manuscript PDF](Separating-Curves-Order-Twelve.pdf) · [LaTeX source](manuscript/main.tex) · [Reproducibility supplement](supplement/README.md) · [Proof-to-evidence map](PROOF_EVIDENCE.md) · [Review record](REVIEW.md) · [Provenance](PROVENANCE.md) · [Citation](CITATION.cff) · [SHA-256 manifest](SHA256SUMS)

## What the main theorem says

Fix a sign Hadamard matrix $H$ of order twelve in its given labeling, and a fixed-point-free involution $\sigma$ of the indices. The two marked transversals are the diagonal and $\sigma$. Theorem 1.1 proves that in each of the two determinant components of $O(12)$ there are a rational conjugator and a rational curve of degree at most eight through $H$, feasible wherever its Gram scalar is positive, with pairwise distinct first derivatives of all 144 normalized entry squares. Consequently, in every sufficiently small prescribed window $\varepsilon>0$, clearing denominators at a small positive parameter gives a proper integer matrix $M$ with nonzero entries and

$$
 F(M)<\varepsilon,\qquad \Delta(M)>c\,\varepsilon,\qquad \sqrt{12/\gamma_M}\,M\to H .
$$

The constant depends on the labeled input. The proof gives no effective height bound and no uniform constant. Its finite part is an exhaustive test over $5\cdot 12! = 2{,}395{,}008{,}000$ reduced inputs. The original census found a success in at least one component for every input; an independent audit implementation established success in each component separately, at two primes.

The earlier [divisible-by-eight paper](https://github.com/Bome2017/euler-magic-every-labeled-hadamard-divisible-eight/releases/tag/v1.0.0) gives no result at orders congruent to four modulo eight; this is the first case. The lifting step is the first-order polar descent of [Rational Jets](https://github.com/Bome2017/rational-jets-polar-descent/releases/tag/v1.1.0).

## Beyond order twelve

For every order $n=8k+4\ge12$ the paper proves a three-condition root criterion with a modular-to-rational lift, a reduction of the root conditions to a point of $\mathbb P^7$ and a six-dimensional child quotient, and restricted-net criteria (Theorems A, B and C) for a frame to succeed. These conditional theorems are mathematical results at every such order. It certifies one explicit order-twelve frame at which every regular flag fails: the relevant low-rank loci are a single projective line of members of rank four and restricted rank two. Proposition A.5 proves the same obstruction at every aligned frame with such a line. All computations at orders 20 and above are sampling experiments on particular labelings; no coverage of every labeling at those orders is claimed. Universal higher-order success remains unproved (Conjecture 7.2). Appendix A, which proves Theorem C and Proposition A.5, has completed independent review (audit `0105477`); the order-twelve theorem does not depend on it.

## Reproduction

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B supplement/replay.py
(cd manuscript && latexmk -norc -pdf -halt-on-error -interaction=nonstopmode main.tex)
~~~

On macOS use `shasum -a 256 -c SHA256SUMS`. The [supplement guide](supplement/README.md) describes the longer census replays.

See [contributions, AI use and verification](CONTRIBUTIONS.md) and [BibTeX](citation.bib). No license is granted for the manuscript, code or data in this package.
