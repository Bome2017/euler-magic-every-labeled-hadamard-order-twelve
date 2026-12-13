# Codex audit request, phase 6ae (note 36)

Base: research/hadamard-euler-targetC-phase6-2026-12-12, after ea024fa. Items continue from 141.

142. Note 36 §1: check the incorporation of 85cd6a0 (Step 7 repair, sum-of-ranks remark, 121/23/98 pencils).
143. Lemma 36.1 (R2 finite or a line) and Lemma 36.2 (rank K <= rank K-bar + 6).
144. Theorem C: (a) real obstructing member; maximal isotropy D in A_v for r = 3, 4; signature (3,7) of P-perp/<P> and
     the embedding of U; the cubic C_d and the translation argument (irreducibility and reducedness of rank >= 3
     quadrics); the semialgebraic count; (b) Zariski properness of the failure set from its real points.
145. Proposition 36.5 and witness.py: the isotropy chain K(P) = 0, K_P(v) = 0, K(v) = 0; I-perp = I in a 4-dimensional
     nondegenerate space; openness of the witness conditions. Replay witness_all.py on logs/A35/hunt2C (15 frames).
146. thmC.R2fin guards (independent endpoints, nonzero-gcd rule, infinity rank > 2) and exq.py exact gcds; replay
     testC.py ident / scalar / replay 3 and exact22.py on seed 3.
147. The seed search (seedsearch.txt): confirm that hunt2B's archived tally is not reproduced and that hunt2C.py
     consumes random numbers exactly as hunt2B.py (diff is two lines).
148. escape.py seed 1, M 12 on the 16 trap labelings (384/384).
