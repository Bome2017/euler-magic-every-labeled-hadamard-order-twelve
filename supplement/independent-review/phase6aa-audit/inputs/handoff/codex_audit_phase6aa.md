# Codex audit handoff, phase 6aa (note 32: direct polar-descent flags for the mixed family)

Inputs: San's mixed_polar_flag_order12.py (sha256 e9bc6156...2aae, copied unchanged to scripts/A30); Rational Jets
v1.1.0 at 853961f (manuscript/main.tex, descent.tex); Codex's first-order audit at 77204dd
(verification/rational-jets-first-order), which already covers the direct criterion, the lift, openness, polar ascent,
the degree-eight construction and the speeds. Items below are what that audit did not cover.

1. Item 116: Criterion 32.3 (San's three conditions, note 32 §5a). Necessity relative to the fixed (v, G); sufficiency
   in characteristic 0; over F_p, p > 6, the gcd-and-Euler step (needs p != 2) and the degree-6 Schwartz-Zippel bound.
   Script: flag.py (crit3), run_crit3.py; log crit3_vs_child_search.log.
2. Item 117: Lemma 32.4 (note 32 §7): hypotheses (i)-(iii) and (b) imply (1)-(3) for generic v. Check the incidence
   count (fiber <= 15 - rank K), the isotropic-dimension bound giving rank <= 8, and S containing ker K.
3. Item 118: the identity-frame counterexamples (sigma_1, Pi = [2,0,4,7,1,6,5,11,3,9,10,8] and the 5 gradient-rank-3 cases in identity_frame_fallbacks.log): W_D = W_A = 4 I_4 exactly,
   gradient rank 3, condition (1) fails at all sampled roots; three random aligned frames pass. Script counterex.py.
4. Item 119: the exhaustive order-12 run (note 32 §6): ex12flag.c, jobs.txt, verify_cert.py; reduction from note 30 §5.
   Check that the regularity test, the frame formula and the certificate format match flag.py's forms.
5. Item 120: speed correction cross-check (note 32 §4a): speed_check.py and compare_speeds.py reproduce Codex's a0, a1.
6. Not claimed: flag existence at every regular labeling of order >= 20 (open; Lemma 32.4 reduces it to choosing an
   aligned frame with (i)-(iii)); higher-order jets; singular labelings (not started, as instructed).
