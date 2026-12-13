# Proof-to-evidence correspondence

Kinds: **proved** (written argument in the manuscript), **verified** (exact computation, or a modular computation that lifts by Lemma 3.2 or the guarded line test of Section 5.5), **experimental** (sampled; each pass certifies one instance only), **conjecture / open**. Audit commits refer to the independent review in [supplement/independent-review](supplement/independent-review); paths are relative to [supplement](supplement/README.md).

| Statement | Kind | Evidence |
|---|---|---|
| Theorem 1.1 (order twelve, both components) | proved, with verified finite part | Lemma 4.1 and Proposition 4.2 below; window argument written in Section 4 |
| Theorem 2.3, Lemma 2.4 (spanning, no forced comparison) | proved | written proofs; audit `71952e7` |
| Lemma 2.7, Proposition 2.8 (polar step, curve of degree ≤ 8) | proved | written proofs reusing [2], with the leaf tangent direction and the normalization X(0) = P of audit `0105477`; exact curve example `archive/scripts/A30/verify_curve.py` |
| Criterion 3.1, Lemma 3.2 | proved | written proofs; audit `88472ba` item 116, `independent-review/phase6aa-audit/proofs/criterion.md` |
| Proposition 3.3 (root reduction), Proposition 3.4 (openness) | proved | written proofs; audit `ccf8fc9` items 121–123, 126 (`independent-review/phase6ab-audit/proofs/root.md`) |
| Lemma 4.1 (label reduction to 5 · 12! pairs) | verified | `independent-review/phase6aa-audit`; original `archive/scripts/A28/rowgroup.py` |
| Proposition 4.2 (census) | verified | at least one component per input: original run; both components separately: independent census `independent-review/phase6aa-audit/census` (primes 8191 and 10007); original run `census/ex12flag.c`, `archive/logs/A30/ex12flag.log`, `census/verify_cert.py` on the archived certificate sample |
| Remark 4.3 (126,784 exceptions and their split) | verified | exact classification, audit `ccf8fc9` item 124; exception list in `independent-review/phase6aa-audit/census` |
| Lemma 5.2, Theorems A (5.3), 5.4, 5.5, B (5.6), Proposition 5.7 | proved | written proofs; audit `8c16818` items 136–139 (`independent-review/phase6ad-audit/proofs/restricted.md`) |
| Guarded line certificates (Section 5.5) | verified where a certificate passed; a failed test is inconclusive | guard audit `0105477` item 146 (`independent-review/phase6ae-audit/certificates/README.md`, `controls.py`) |
| Theorem 5.8, Corollary 5.9, Lemma 5.10 (aligned frames) | proved | written proofs incorporating the step-7 repair; audit `85cd6a0` items 127–131 (`independent-review/phase6ac-audit/proofs`) |
| Table 2 (130 placements) | verified (classification); experimental (selection) | `independent-review/phase6ad-audit/certificates`, `obstruction/hunt2B_seed51.log` |
| Theorem 6.1 (a)–(e) | verified | `obstruction/check_frame.py`, `obstruction/frame_forms.json`; audit `8c16818` item 141 (`independent-review/phase6ad-audit/frame`) |
| Theorem 6.1 (f) | proved | written isotropic-plane argument; hypotheses checked at a probe by `obstruction/witness.py` |
| Recovery of the frame (seed 51, row 73,493) | verified | byte-identical replay log; audit `8c16818` item 140 (`frame/recover.py`); ten probes reconstructed by the reproducing replay |
| Section 6.3: 93 of 107 seed-3 placements certified by Theorem C | verified | exact ledger `independent-review/phase6ae-audit/certificates/seed3.jsonl`, `exact.py`, `independent.log` (audit `0105477` item 146) |
| Section 6.3: 13 further direct successes | experimental | stored counts of the original experiment, `archive/logs/A35/hunt2C/seed3.log`; replayed counts, not regenerated probes |
| Section 6.3: one obstructed placement (row 78,788) | proved (Proposition A.5), hypotheses verified | `independent-review/phase6ae-audit/witnesses/check.py`, `check.log` |
| Section 6.4: 384 escape placements (16 labelings × 24 frames) | experimental; each placement verified over Q | `independent-review/phase6ae-audit/certificates/escape.jsonl`, `escape.log`, `replay.py` (count-sentinel correction); audit `0105477` item 148 |
| Proposition 7.1 and every result of Sections 2, 3, 5 and Appendix A at orders n ≥ 20 | proved (conditional theorems at every n = 8k+4 ≥ 12) | written proofs; they do not assert that their hypotheses hold at every labeling |
| Table 3 (orders 20–44) | experimental, particular labelings only | `archive/logs/A32`–`A35` |
| Conjecture 7.2, open problems of Section 7, success at every labeling of any order n ≥ 20 | conjecture / open | — |
| Lemmas A.1–A.2, Theorem C (A.3), Corollary A.4, Proposition A.5 | proved | written proofs incorporating the audit's replacement arguments (fixed-direction comparison, uniform incidence, pointwise proof of A.5); audit `0105477` items 142–145 (`independent-review/phase6ae-audit/proofs/manuscript.md`, `proofs/theoremC.md`, `witnesses/README.md`); working note 36 and `archive/scripts/A35` |
