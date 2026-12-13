# Reproducibility supplement

**Rational Separating Curves at Every Labeled Order-Twelve Hadamard Matrix and Low-Rank Obstructions to Polar Descent**
Sanjit Singh Mehat · Independent Researcher · December 2026

This directory contains the pinned inputs, exact certificates and checking programs behind the computer-assisted parts of
the article, the independent review material, and an archive of the research scripts and logs at the freeze commit. The
article supplies the proofs that reduce each statement to these computations.

## Commands

From this directory, with CPython 3.10 or later, NumPy and SymPy:

~~~sh
python3 -I -B replay.py            # manifests, pinned inputs, all archived certificates, exact frame checks
python3 -I -B replay.py --quick    # the same with six certificate files
python3 -I -B replay.py --build-census   # also compiles ex12flag.c and replays one census slice (about 8 minutes)
python3 -I -B replay.py --note36 full    # note 36 audit in full, including the corrected escape replay (about 6 minutes)
~~~

By default `replay.py` also runs the note 36 audit's records mode in a temporary copy (`--note36 exact` adds the exact
seed-3 ledger, about 40 seconds; `--note36 none` skips it). The escape replay must go through that wrapper: the archived
`escape.py` reads every brace line of `ident16.log`, including an appended correction for row 78,021 after the count
sentinel, and would run 24 extra trials. The wrapper keeps the sixteen records before the sentinel and requires distinct
rows; its output is byte-identical to the archived log.

The tested environment used CPython 3.13, NumPy 2.5, SymPy 1.14 and mpmath 1.3 on Ubuntu 24.04; the note 36 audit pins
NumPy 2.3.1 and also passed in full here with NumPy 2.5. The full census in each determinant
component is replayed with the independent audit's own script (see below); it takes many CPU hours.

## Pinned inputs

| File | SHA-256 | Content |
|---|---|---|
| [inputs/h12.txt](inputs/h12.txt) | `1ab192c1…c47d1` | The order-12 representative H used by every census |
| [inputs/sig.txt](inputs/sig.txt) | `fa5df948…293f9` | The five σ-orbit representatives (orbit sizes 5,940, 1,584, 1,980, 495, 396) |
| [inputs/sigma_reps.json](inputs/sigma_reps.json) | `2f622e95…07517` | Same representatives with orbit sizes |
| [inputs/unresolved.json](inputs/unresolved.json) | `ab09acf0…55288` | The recovered rank-four frame as classified by the audit |
| [inputs/row73493.json](inputs/row73493.json) | — | Row 73,493: σ index, column permutation and conjugator (entries mod 1,000,003) |

Full hashes are in [SHA256SUMS](SHA256SUMS). [lib/hadfam.py](lib/hadfam.py) builds the three quadrics of the mixed
family, modularly and exactly; it is assembled from the research scripts with paths made relative and no change of logic.

## Proof and evidence map

| Article | Evidence in this supplement |
|---|---|
| Lemma 4.1 (label reduction) | [Group check](independent-review/phase6aa-audit/README.md) in the audit; original [rowgroup.py](archive/scripts/A28/rowgroup.py) and [log](archive/logs/A28/rowgroup.log) |
| Proposition 4.2 (census), both components | [Independent census](independent-review/phase6aa-audit/census/README.md): engine, per-job logs, [summary](independent-review/phase6aa-audit/census/summary.log), replay script |
| Proposition 4.2, original run | [Census engine](census/ex12flag.c), [summary log](archive/logs/A30/ex12flag.log), [certificate sample](census/ex12_certificates_sample.tar.xz), [checker](census/verify_cert.py) |
| Remark 4.3 (126,784 exceptions) | [Exception list](independent-review/phase6aa-audit/census/exceptions.txt.xz) and exact classification in [phase6ab-audit](independent-review/phase6ab-audit/README.md) |
| Theorem 1.1(b), degree-eight curves | [verify_curve.py](archive/scripts/A30/verify_curve.py) and [log](archive/logs/A30/verify_curve.log) for an exact curve; general passage proved in Section 2 (Proposition 2.8) |
| Criterion 3.1, Lemma 3.2, Proposition 3.3 | Proofs in the article; audit proofs [criterion.md](independent-review/phase6aa-audit/proofs/criterion.md) and [root.md](independent-review/phase6ab-audit/proofs/root.md) |
| Theorems A, B, 5.4, 5.5, Proposition 5.7 | Proofs in the article; audit in [phase6ad-audit/proofs/restricted.md](independent-review/phase6ad-audit/proofs/restricted.md) |
| Theorem 5.8, Lemma 5.10 (aligned frames) | Proofs in the article; audit in [phase6ac-audit/proofs](independent-review/phase6ac-audit/proofs) |
| Table 2 (130 placements) | [phase6ad-audit/certificates](independent-review/phase6ad-audit/certificates/README.md) and [hunt2B_seed51.log](obstruction/hunt2B_seed51.log) |
| Theorem 6.1 (rank-four frame) | [check_frame.py](obstruction/check_frame.py), [frame_forms.json](obstruction/frame_forms.json), [witness.py](obstruction/witness.py); audit [frame](independent-review/phase6ad-audit/frame/README.md) |
| Recovery of the frame (seed 51) | [hunt2B_seed51.log](obstruction/hunt2B_seed51.log) is byte-identical to the archived [hunt2B.log](archive/logs/A34/hunt2B.log); audit [recover.py](independent-review/phase6ad-audit/frame/recover.py) |
| Lemmas A.1–A.2, Theorem C, Corollary A.4, Proposition A.5 | Proofs in the article; audit [proofs/manuscript.md](independent-review/phase6ae-audit/proofs/manuscript.md), [proofs/theoremC.md](independent-review/phase6ae-audit/proofs/theoremC.md), [witnesses](independent-review/phase6ae-audit/witnesses/README.md) |
| Section 6.3 (93 of 107 seed-3 placements by Theorem C) | [Ledger](independent-review/phase6ae-audit/certificates/seed3.jsonl), [exact.py](independent-review/phase6ae-audit/certificates/exact.py), [independent.log](independent-review/phase6ae-audit/certificates/independent.log); the 13 direct successes are stored counts in [seed3.log](archive/logs/A35/hunt2C/seed3.log) (experimental) |
| Section 6.4 (384 escape placements) | [escape.jsonl](independent-review/phase6ae-audit/certificates/escape.jsonl), [escape.log](independent-review/phase6ae-audit/certificates/escape.log), wrapper [replay.py](independent-review/phase6ae-audit/certificates/replay.py); experimental |
| Section 7, Table 3 | Experimental logs in [archive/logs](archive/logs) (A32–A35); no universal statement is claimed |

## Independent review

[independent-review](independent-review) holds five audit directories exactly as committed by the independent auditor
(Codex), each with its own manifest and replay script:

| Directory | Commit | Scope |
|---|---|---|
| phase6aa-audit | `88472bae9994df311ad83fcb10b57e867cf93c17` | Label reduction, root criterion, two-component census, certificates |
| phase6ab-audit | `ccf8fc9305118d6862083ddd3b2ed67ccf4478f6` | Root reduction, curve criteria, exception classification |
| phase6ac-audit | `85cd6a08140712f1183a77bf1544b50231923d0e` | Aligned frames, simple spectrum |
| phase6ad-audit | `8c16818a5c6c31ad26c157508a4f738e77c18bb8` | Restricted net, seed recovery, rank-four frame |
| phase6ae-audit | `010547712cc0332957a5885b24f2f1c8277e6e3d` | Note 36 and Appendix A, guarded certificates, seed-3 ledger, escape experiment; [integration handoff](independent-review/phase6ae-audit/INTEGRATION.md) |

Their contents are authored by the auditor and are reproduced unchanged, except that links to the private research repository are replaced by the commit identifiers they named (see [../PROVENANCE.md](../PROVENANCE.md)). See also [../REVIEW.md](../REVIEW.md).

## Archive

[archive](archive) copies the research scripts and logs of phases A28–A35 and working notes 30–36 from the freeze commit
`3ec49f89bedeee68d5688344e316b7dc1677594d`. The scripts refer to the original workspace paths and are kept for provenance,
not as standalone programs. The notes are frozen; where the article differs from them, the article is current (see
[../REVIEW.md](../REVIEW.md)). In particular note 36's statement that the unresolved frame was lost is superseded by the
recovery above.

The package contains original verification programs and data. Python, NumPy, SymPy and C toolchains are obtained
separately and remain subject to their own terms. No license is granted by this supplement.
