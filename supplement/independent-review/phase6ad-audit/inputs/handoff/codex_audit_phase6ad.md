# Codex audit request, phase 6ad (note 35)

Base: research/hadamard-euler-targetC-phase6-2026-12-12, after 807047d. Items continue from 134.

135. Note 35 §1: check the incorporation of ccf8fc9 (Corollary 33.5 chain and parity argument cited, zero-gcd defect
     scope, strict 265 / weak 119 / pooled 384 at order 12, order-20 pooled). Confirm note 34's Theorem 34.1 applications
     do not depend on the unguarded routines.
136. Lemma 35.1: (1)∧(2) at v iff v-bar lies in no ker K-bar (K in N nonzero). Check ann T = N_P, K_v(P) = 0, and the
     converse K-bar v-bar = 0 ⇒ K(v) = 0.
137. Theorem A: strata count (rank 0 excluded, rank 1 finite via rank F0-bar >= 6 and the rank-2 pencil argument,
     rank <= 2 of dimension <= 1), dim I <= 6, and the converse under compression.
138. Theorem B: dim S ∩ T = 7 (H1_v, H2_v independent on T), rank K <= 8 and rank K-bar <= 4 from isotropy, and the
     explicit use of noncompression for K-bar != 0. Check B ⊆ X8 and openness of B finite.
139. thmB.Bfin: independent endpoints, Cauchy–Binet reduction to minors, strict_gcd (nonzero gcd over nonzero
     projections only, trimmed length exactly 1), infinity test on K2 and its restriction; restricted matrix built from a
     basis of T (P in the radical). Replay the three strict_gcd controls.
140. Replay negB.py (expect: B never applies; (1)(2) fail at every sampled root of the 2,456 compressed rows and hold at
     the 16 non-compressed rows), scalarB.py (5/5 apply, X8 not certified finite), and hunt2B.py seed 1, M 12 (tally in
     logs/A34/hunt2B.log). Check that the 17 "B finite, X8 not finite" frames are outside Theorem 34.1 (no simple-spectrum
     member) and succeed directly; optionally run Theorem 33.3 on them.
141. The one non-compressed frame with B not certified finite and no success at 10 roots (hunt2B): classify if cheap.
