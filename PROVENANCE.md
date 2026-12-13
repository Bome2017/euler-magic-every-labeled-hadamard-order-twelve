# Provenance

## Sources

- **Research freeze.** Exploratory research was frozen at commit `3ec49f89bedeee68d5688344e316b7dc1677594d` of the private research repository (branch `research/hadamard-euler-targetC-phase6-2026-12-12`, directory `hadamard-euler-targetC-priorities`). The working notes, scripts and logs used here are copied from that commit into [supplement/archive](supplement/archive) without change.
- **Independent review.** The audit directories in [supplement/independent-review](supplement/independent-review) are exported from commits `88472bae9994df311ad83fcb10b57e867cf93c17`, `ccf8fc9305118d6862083ddd3b2ed67ccf4478f6`, `85cd6a08140712f1183a77bf1544b50231923d0e`, `8c16818a5c6c31ad26c157508a4f738e77c18bb8` and `010547712cc0332957a5885b24f2f1c8277e6e3d` (branch `verification/hadamard-note36-independent`, the completed note 36 audit); each carries its own SHA-256 manifest, which `supplement/replay.py` checks. In this public edition, links to the private research repository in fourteen Markdown files of these audits are replaced by the commit identifiers and paths they named, and the five audit manifests are updated to match; no other audit file differs from its commit. Two earlier audits, `71952e7fdcff7bb4cd1b8df1007bdfeab4aa3319` and `77204dd1c28ef73beed7db867ad914d1e502adbe`, are cited by commit.
- **Prepared for this package (13 December 2026).** The manuscript, revised to incorporate the note 36 audit from manuscript source commit `ad329bcf0377b054da4b6b166f57a98fb1e31684`; [supplement/lib/hadfam.py](supplement/lib/hadfam.py), [census/verify_cert.py](supplement/census/verify_cert.py) and [obstruction/witness.py](supplement/obstruction/witness.py), which are the research scripts with paths made relative and no change of logic; [obstruction/check_frame.py](supplement/obstruction/check_frame.py) and [dump_forms.py](supplement/obstruction/dump_forms.py), written new to check Theorem 6.1; [obstruction/hunt2B_seed51.log](supplement/obstruction/hunt2B_seed51.log), a replay of the archived driver with seed 51; and the documentation files.

- **Public archival edition v1.0.0 (13 December 2026).** Published from the approved manuscript edition `d8f9bc0d585c24fd4c2cd3a68a89f01c26e9dfb0`. Besides the audit links above, the only changes are the release labels in `manuscript/main.tex` (running head and date line), `README.md`, `CITATION.cff` and `citation.bib`, this paragraph, and the regenerated PDF and SHA-256 manifests. The mathematical text is unchanged.

No new research, census, conjecture investigation or paid API generation was carried out after the freeze. The replays above reproduce archived results.

## Pinned data

| Item | SHA-256 |
|---|---|
| Order-12 representative `supplement/inputs/h12.txt` | `1ab192c11e2b667843223e172dfb2017c8bdb70581c57db6f7c34f34962c47d1` |
| σ representatives `supplement/inputs/sig.txt` | `fa5df948cee855a1664a4cacf04b396a622e39406cd299d116b81205a20293f9` |
| σ representatives with orbit sizes `supplement/inputs/sigma_reps.json` | `2f622e95553dc6c2ec3d26e32317da5431e00977b7dcfbc8e4271627fa007517` |
| Recovered rank-four frame `supplement/inputs/unresolved.json` (identical to `phase6ad-audit/frame/unresolved.json`) | `ab09acf05269d71fb4728ffe7ad2380e3e70b3cd57eb6c49e19ddac44e555288` |
| Full certificate set of the original census (18.6 MB, not included; hash as recorded in working note 32) | `6bbc604a…9727` |

## Related publications

- S. S. Mehat, *Near-Flat Proper Integer Euler Magic Matrices at Every Labeled Hadamard Matrix of Order Divisible by Eight*, release v1.0.0, 12 December 2026, commit `372097b`.
- S. S. Mehat, *Rational Jets on High-Rank Intersections of Quadrics by Recursive Polar Descent*, release v1.1.0, 12 December 2026, commit `853961f`.

The manuscript's Table 1 separates the material reused from these releases from what is new here.
