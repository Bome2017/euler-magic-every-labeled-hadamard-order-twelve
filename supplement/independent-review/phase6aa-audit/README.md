# Private mathematical audit • Note 32, items 116–120

**Verdict.** The order-12 flag theorem passes a complete independent census. Every reduced input is regular and admits a successful rational flag. The original run establishes the existence of a frame in **at least one** orientation component. The independent calculation in this directory tests **both components separately** and succeeds for each input in each component. After transport and open-set intersection, the result holds at every prescribed order-12 labeling.

[Theorem, dependencies and prescribed-window proof](proofs/order12.md) · [Independent census](census/README.md) · [Result log](census/summary.log) · [Certificate review](certificates/README.md)

## Findings

| Item | Status | Conclusion |
|---|---|---|
| 116 | [Written proof passes](proofs/criterion.md) | For a fixed admissible root and pivot the three tests are necessary and sufficient for a regular full flag in characteristic zero and over prime fields with $p>6$. The gcd step uses odd characteristic. The nonzero polynomial of degree six gives the $1-6/p$ lower fraction. |
| 117 | [Strengthened lemma proved](proofs/incidence.md) | With independent base gradients, no geometric member of rank at most six, and (b) at every rank-seven and rank-eight member, the generic conclusion holds without a finiteness assumption. The full preimage dimension is $13-r$ under (b), and the actual fiber in the tangent has dimension $11-r$. Both ranks force a maximal isotropic eight-space to contain the radical. |
| 118 | [Exact obstructions](controls/README.md) | The explicit example and all five additional inputs are obstructed at the identity. One of the five has nonscalar quaternion Gram blocks. A different one passes test (1) at a checked tangent and fails (2). The handoff's uniform description needs correction. |
| 119 | [Computer-assisted proof](census/README.md) | Both complete runs, at 8,191 with caching and 10,007 without result caching, account for all 2,395,008,000 reduced pairs, with zero nonregular pairs and zero final failures in either component. The second run used undefined-behavior sanitization. |
| 120 | [Exact speed and curve comparison](controls/speed.log) | The supplied script, curve, flag and two factors agree with 77204dd. The derivative is the positive 8,049-bit product times the primitive tangent. The limit of $\Delta/F$ at this one example is approximately $9.863713506161\cdot10^{-7}$. |

**Geometric qualification.** In the mixed net $F_0$ is invertible. Its determinant polynomial is nonzero, so the rank-at-most-nine locus in the parameter plane automatically has dimension at most one. The *original* hypotheses of Lemma 32.4 imply condition (R) here. Note 32's incomparability claim misses this fact. The strengthened argument admits rank seven under (b). Its hypotheses are not inferred from finite prime-field point scans. They are unnecessary for the exhaustive direct-flag proof.

**Orientation qualification.** The quaternion reflection fixes the seven supported octonion operators. It need not fix the full mixed pencil. Success of one full-frame test alone cannot simply be transferred to the opposite determinant sign. The [separate verification](census/README.md) starts at $I$ and at the sign flip on the first quaternion coordinate. A common test with octonion-supported velocities certifies 2,394,239,088 inputs across both signs. The remaining 768,912 inputs receive full tests with each sign and replacement frames of the required determinant as necessary. Their outcomes are computed with exact arithmetic. The primed conjugator at which a separating tangent is obtained may differ from the frame certifying flag existence.

## Census and evidence boundaries

* The [fixed input files](inputs/SHA256SUMS) match the previously audited Hadamard representative and all five involution representatives byte for byte. The [classification and group checker](group/README.md) again proves coverage, with no inequivalence assumption. The representative sizes, sign and simultaneous permutation transport, ambient regularity and modular pivot checks are included.
* The [archived full-run log](inputs/logs/A30/ex12flag.log) sums to 2,394,876,433 first-attempt successes and 131,567 later successes, of which 126,784 used a new frame. The original 60-job random stream was replayed for 10,001 inputs per job under sanitizer, 600,060 in total. All 118 certificate rows from those prefixes match byte for byte. The first-attempt and retry-stage tallies for the entire original stream are log reconciliations. The complete independent runs use the simpler three-condition root test and a different traversal.
* The **exact identity-frame exception set** has 126,784 members and matches all 60 reported job counts. Among these, 124,312 have deficient gradients, 2,456 have a nonzero combination vanishing on the tangent, and 16 have an obstructing rank-at-most-four pencil. These are obstructions to regular full flags at that specific frame. The reported 124,320 gradient failures count attempts, including failures on replacement frames. For the opposite initial frame the independent procedure switched frames 127,660 times. No necessity statement is made for that second count.
* [The archived sample](inputs/logs/A30/ex12_certificates_sample.tar.xz) contains **12,000 original certificate rows**. All pass the stricter independent verifier and the original Python verifier. The [five log counts](inputs/logs/A30/ex12_verify_certificates.log) sum to 150,783. The remaining 138,783 original rows are absent from this source commit. A separate [deterministic verification](certificates/targeted.log) regenerates and checks **fresh explicit flags for all 150,783 expected positions**, including 23,999 stride-only positions and the 126,784 identity exceptions. The exact intersection of the 24,000 stride slots with the exception set consists of one slot. Fresh witnesses verify these cases without authenticating absent historical bytes.
* The cache uses equality of the integer entries, with no acceptance by hash alone. Equality of the quaternion Gram pairs saves 593,956 full tests across both orientations. The larger saving comes from sharing a restricted test across 24 prefix orders and two signs. Both field runs give the same positive-frame exception list, also verified by characteristic-zero arithmetic.

## Source and replay

The branch starts directly at the pinned commit (private research repository, commit `9014158`) and adds only this directory. The [handoff](inputs/handoff/codex_audit_phase6aa.md), [note 32](inputs/notes/32_direct_polar_flags.md) and 43 other inputs were compared to their Git blobs and the source manifest. The note 30 audit (private research repository, commit `71952e7`, `phase6y-audit`) and first-order audit (private research repository, commit `77204dd`, `first-order-audit`) are preserved. The group subdirectory is an unchanged copy from the first of these. Legacy inputs under inputs retain their historical paths. Use the isolated replay drivers.

From a clean extracted directory, use Bash, C11 and C++17 with undefined-behavior sanitizer support, Python, NumPy and SymPy. The actual verification used CPython 3.13.2, NumPy 2.3.1, SymPy 1.14.0 and Apple Clang 21.0.0 on x86-64. The drivers make no network calls.

~~~sh
python3 -I -B verify.py
bash replay.sh --stored
~~~

The stored mode checks the [manifest](SHA256SUMS), reruns the group classification, verifies stored census records, input positions, exact obstructions and the speed correction, and replays the archived and fresh explicit flag tests. To regenerate the two complete root censuses as well, use

~~~sh
bash replay.sh --full
~~~

The [census-only driver](census/replay.sh) runs two low-priority processes. The [optional original-certificate verifier](certificates/README.md) can also read the complete historical files if recovered separately. No higher-order construction search is part of this audit.

Sanjit Singh Mehat directed the investigation. Duet supplied the pinned development, the initial exhaustive run and its review handoff. The source attributes the three-condition criterion to the author. ChatGPT proposed the strengthened lemma. Codex performed the independent proof checks, implementations and private archival work. This is a written and computer-assisted audit, without a claim of peer review or end-to-end Lean verification. No geometric frame theorem at higher orders, higher-jet result, labeling-independent numerical bound or public revision is asserted.
