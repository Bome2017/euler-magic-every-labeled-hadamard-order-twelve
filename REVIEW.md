# Independent review record

The research was reviewed in stages by an independent AI-assisted auditor (Codex) working in separate private branches with its own implementations. Each audit is identified by commit in the private research repository. The five audits behind the results are reproduced unchanged in [supplement/independent-review](supplement/independent-review). These checks are not independent human peer review or end-to-end formal verification.

| Commit | Items | Scope | Outcome |
|---|---|---|---|
| `71952e7fdcff7bb4cd1b8df1007bdfeab4aa3319` | — | Order-twelve label reduction; mixed spanning (Theorem 2.3) | Passed |
| `77204dd1c28ef73beed7db867ad914d1e502adbe` | — | First-order formulas; speed comparison | Passed |
| `88472bae9994df311ad83fcb10b57e867cf93c17` | 116–120 | Root criterion and lifting; exhaustive census in **both** determinant components | Passed, with correction 1 |
| `ccf8fc9305118d6862083ddd3b2ed67ccf4478f6` | 121–126 | Root reduction, curve criteria 5.4 and 5.5, exact classification of the 126,784 identity-frame exceptions | Passed |
| `85cd6a08140712f1183a77bf1544b50231923d0e` | 127–134 | Aligned frames (Theorem 5.8), simple spectrum | Passed after corrections 4 and 5; Conjecture 34.6 withdrawn |
| `8c16818a5c6c31ad26c157508a4f738e77c18bb8` | 135–141 | Lemma 5.2, Theorems A and B, Proposition 5.7, guarded certificates, seed recovery, exact rank-four frame | Passed, with corrections 2, 3, 6 and 7 |
| `010547712cc0332957a5885b24f2f1c8277e6e3d` | 142–148 | Note 36 and Appendix A: Lemmas A.1–A.2, Theorem C, Corollary A.4, Proposition A.5; guarded certificates and the seed-3 ledger; escape experiment | Passed, with corrections 8–15; item 147 superseded by the seed-51 recovery |

## Corrections adopted in the manuscript

1. The first census run establishes success in at least one component for each labeling. Both components rest on the second, two-component census.
2. The quantifier of Lemma 5.2 ranges over original members K ≠ 0, including those with K̄ = 0 (working note 35, Lemma 35.1, was worded too narrowly).
3. The hypotheses of Theorem B imply those of Theorem 5.5 (Proposition 5.7). Theorem B is presented as an effective certificate for a subset of the hypotheses of Theorem 5.5, not as an independent criterion. Working note 35's statement that the hunt frames "escape every earlier criterion" is withdrawn.
4. An inclusion used for the scalar-block case at rank seven was false; Corollary 5.9 replaces it, using Theorem 5.8.
5. In the proof of Theorem 5.8, the octonion unit is a radical vector only in the scalar case; step 7 now argues through the surjections W → U and W → U₀.
6. Line tests must reject a family that vanishes identically on the line (guarded line test, Section 5.5).
7. The reproducing seed of the targeted experiment is 51, not 1 as an earlier handoff stated. Working note 36's statement that the unresolved frame was lost is superseded: the frame is row 73,493 (zero-based) of the frozen exception list, slot 9, index 110 of 130. The ten probes cited in Section 6.2 are those reconstructed by the reproducing replay; the original output did not print this placement.
8. Theorem C (A.3) is stated for a real frame. Its proof now gives the fixed-direction comparison on the complex quadric, with the derivative of the ratio and the leading-coefficient comparison, and counts failures through a uniformly defined semialgebraic incidence over all members of N_v and all radical vectors. Rational conclusions are drawn only when the frame data are rational. Corollary A.4 replaces only (E3) by finiteness of R₂.
9. Proposition A.5 is proved directly at every admissible root, including roots where the two planes coincide; the exact witness is retained as a verified example, not as part of the proof.
10. The multiplication tables are the fixed integral Cayley–Dickson matrices; anticommutation is stated for distinct positive indices; at an aligned frame each nonzero entry of CM(x)Cᵀ is a signed variable; the spanning step uses a third form independent of the two marking forms.
11. Polar-row self-evaluations carry no factor two under the convention K_x = B_K(x,·). The polar step uses a polynomial numerator and denominator with d(0) ≠ 0; the leaf uses a tangent direction y = z with J_w(z) = 0, and its degree is at most two.
12. The final curve is normalized by X(t) = α⁻¹X_raw((α/β)t), so X(0) = P and Y(0) = H. The prescribed window needs 0 < ε < 2At₀. The curve is feasible wherever its Gram scalar is positive; proper integer matrices are the denominator-cleared specializations at t > 0.
13. The census attribution: the original run establishes at least one component per input; both components separately rest on the independent census, which was not reproduced by both implementations.
14. Guarded line tests certify only when they pass; a failed test is inconclusive. Validation claims are limited to traced positive exits and independently checked instances, and Table 2 describes the 130 placements as selected by a modular filter and then classified exactly.
15. The escape experiment has sixteen labelings and 384 placements (192 block-preserving, 192 general). A path-only replay of the archived parser also read an appended erratum row and ran 24 extra trials; those are excluded, and the corrected replay is byte-identical to the archived log. In Section 6.3, Theorem C certifies 93 of the 107 seed-3 placements (71 with B finite, 22 more with R₂ finite among the 36 outside Theorem B); 13 further successes are stored observations of the original experiment, and one placement is a proved obstruction.

## Checks made for this paper

- The driver of the targeted experiment was rerun with seed 51 and M = 12. Its output is byte-identical to the archived log (`supplement/obstruction/hunt2B_seed51.log` against `supplement/archive/logs/A34/hunt2B.log`), and its unresolved record is row 73,493 with the frame data file of SHA-256 `ab09acf0…55288`.
- `supplement/obstruction/check_frame.py` recomputes Theorem 6.1 (a)–(e) over Q from the integer inputs, separately from the audit's symbolic checker.
- `supplement/census/verify_cert.py` re-verifies every certificate of the archived sample of the original census in Python, independently of the C engine.
- The seed-3 counts written into Section 6.3 were checked against the audit's ledger (`phase6ae-audit/certificates/seed3.jsonl`, `independent.log`) and the archived `replayC3.log`: 71 + 22 = 93 certified by Theorem C, 13 stored direct successes and 1 obstruction (row 78,788, full rank four, restricted rank two), 107 in all.
- `supplement/replay.py` runs the phase6ae audit's records mode, including its corrected escape wrapper, when CPython and SymPy are available; see the supplement guide.

Working notes 27–36 are preserved unchanged in the research repository and in `supplement/archive/notes`. Corrections are recorded here and in Section 8 of the manuscript rather than edited into the notes.
