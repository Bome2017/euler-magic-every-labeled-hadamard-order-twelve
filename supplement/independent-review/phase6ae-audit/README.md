# Note 36 · Final independent verification, items 142–148

**Retain Appendix A with the corrections in [the integration handoff](INTEGRATION.md).** The mathematical statements pass in their stated mixed setting with real frame data and the arithmetic qualifications below. Theorem C is valid. The shorter manuscript proof omits the definition needed to justify the dimension count. No new mathematical investigation is needed to close this audit.

| Pin | Source |
|---|---|
| Research | 3ec49f89bedeee68d5688344e316b7dc1677594d (private research repository, commit `3ec49f8`, `hadamard-euler-targetC-priorities`) · [Note 36](inputs/notes/36_rank_two_restricted_pencils_theorem_C.md) · [Handoff](inputs/handoff/codex_audit_phase6ae.md) |
| Manuscript | ad329bcf0377b054da4b6b166f57a98fb1e31684 (private research repository, commit `ad329bc`, `order12-separating-curves-manuscript`) · [Appendix A snapshot](inputs/manuscript/conditional.tex) |
| Accepted predecessor | 8c16818a5c6c31ad26c157508a4f738e77c18bb8 (private research repository, commit `8c16818`, `phase6ad-audit`) · [Recovered frame](inputs/previous/unresolved.json) |

## Decision ledger

| Item | Verdict | Evidence and qualification |
|---|---|---|
| 142 | Pass | [Incorporation review](proofs/manuscript.md). The nonscalar case uses $e\notin U_0$. Use the sum of generic block ranks. The previous 121 spans split into 23 degenerate and 98 nondegenerate. The counts apply to the frozen data. |
| 143 | Pass | [Lemmas 36.1–36.2](proofs/manuscript.md). Work in the projective parameter plane. Three noncollinear points force independent rank-two image spaces and exactly three points. Otherwise an infinite closed locus is a whole line. Codimension three costs at most six in rank, giving $R_2\subseteq\mathcal B$. |
| 144 | Pass with proof clarification | [Theorem C and Corollary 36.4](proofs/theoremC.md). The real obstructing member, signature $(3,7)$, radical containment, fixed-direction cubic, complex cone argument, uniform semialgebraic incidence and rational density all pass. Restore the incidence and leading-coefficient comparison in Appendix A. Rational conclusions require rational data. |
| 145 | Pass with proof clarification | [Rank-four proof and exact checks](witnesses/README.md). All 15 stored placements on ten labeling rows pass, as do the 16 fixed identity obstructions and the separate accepted placement. The entire line has full rank four and restricted rank two in these cases. The pointwise proof handles coincident lines. A single witness does not establish the global rank upper bound. |
| 146 | Pass | [Guard, gcd and replay ledger](certificates/README.md). The identity control, five scalar fixtures, replay 3, exact22 and witness_all reproduce the archived outputs. For the 107 seed-3 placements, 71 have finite joint locus. Of the remaining 36, 22 have finite $R_2$ and 14 have a rank-two line. Independent characteristic-zero checks establish those loci. The stored direct counts in replay mode remain attributed to the original experiment. |
| 147 | Superseded | [Static check and prior recovery](certificates/controls.log). The recorded 33 seeds excluded 51. The two executable changes in hunt2C preserve random consumption. Use seed 51, row 73493, slot 9, capture index 110. The manuscript's recovered JSON and seed-51 output match the earlier Git blobs. No seed search was repeated. |
| 148 | Pass after input correction, experimental | [Escape checks](certificates/README.md). The committed parser rereads an appended correction for row 78021. The path-only run therefore included 24 extra trials on that duplicate row. Excluding this erratum reproduces the exact 384-record experiment, split 192 and 192. Each recorded placement passed independent rational checks. No coverage beyond those placements is inferred. |

## Publication boundaries

* The main order-twelve result does not depend on this appendix. The [manuscript review](proofs/manuscript.md) and [integration handoff](INTEGRATION.md) identify local corrections to the supporting text, including the actual multiplication matrices, the tangent requirement at the leaf, normalization at the Hadamard point, polar factors and the two-component evidence attribution.
* Retain finite $R_2$ as a sufficient condition under (F1) and noncompression. A line is necessary if all roots fail under those hypotheses. The converse and a general rank-four classification do not follow. Preserve the experimental designation of the frame-escape and pencil patterns.
* The review is an AI-assisted written and computational audit. It makes no claim of human peer review or full formal verification. The research notes, manuscript branch, earlier audits and public editions are unchanged. No completed census, seed search or higher-order enumeration was run.

## Reproduction

Use a clean extraction, Bash, diff and CPython 3.13.2 with the [pinned packages](requirements.txt). The inventory rejects additional files. All commands run offline.

~~~sh
bash replay.sh --records
bash replay.sh --exact
bash replay.sh --full
~~~

Each mode includes earlier checks. Records mode verifies the manifests, guards, seed provenance, scalar probe counts and all rank-four witnesses. Exact mode also calculates the seed-3 loci and verifies all 384 stored placements. Full mode adds direct replays of the pinned controls, including the longer exact22 symbolic computation. It reads only the accepted exception rows and archived records for the negative and witness tests. The path-only historical escape parser should not be run on the unfiltered erratum file. Use the wrapper.

[Input manifest](inputs/SHA256SUMS) covers 69 files from the research pin, 11 manuscript sources and six inherited verification files. Each was matched to its Git blob. The 68 included research scripts, logs and notes were also checked against the manuscript supplement's archive. [SHA256SUMS](SHA256SUMS) covers all audit files except itself. The exact verification commit is the URL pin of this directory and is available from Git or the standalone ZIP comment.
