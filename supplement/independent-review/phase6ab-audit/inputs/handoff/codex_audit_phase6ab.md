# Codex audit handoff, phase 6ab (note 33), items 121-126

Source: branch research/hadamard-euler-targetC-phase6-2026-12-12 (commit after 9014158). Read note 33 first.

121. §2: San's root reduction. Check descent to P(T/<P>) (dim 7), pivot independence modulo N_v, and descent of (2), (3)
     to S/<P,v> (dim 6), including v not in <P> when (1) holds.
122. Theorem 33.2: with independent gradients and X8 finite, success iff not compressed. Check the fibre bound for rank
     >= 9 (projective <= 4 in P^7), the F_K != T step, and the isotropic step (r <= 8) for (3).
123. Theorem 33.3: curves of rank 7-8 with (b), or dim Lambda_K = 2 with a codimension-2 base locus. Check
     dim(N_P ∩ im K) = dim Lambda_K and the N_v = Lambda_K step.
124. cert2.py soundness: mod-p lifting of gradient rank, non-compression, and X8 ∩ L = ∅ (gcd of det(A K B) on a line
     plus the point at infinity). Replay negctl12.py on census/exceptions.txt.xz (88472ba): expected 124,312 / 2,456
     (1,552 + 904) / 16 and no row "g3, not compressed, X8 finite".
125. Proposition 33.4 (Veronese step: a plane through [I4] meets the rank <= 1 locus finitely) and Corollary 33.5
     (Lambda_K = L0 via the specialization bound on the augmented rank; base locus of two irreducible non-proportional
     quadrics). blockcrit.py, scalar_case.py.
126. Proposition 33.6: openness of the success set in a component (projection of an open set of the projective bundle
     P(T_C/<P>)) and density of rational C. Order-20 tables in §5 are experimental only.
