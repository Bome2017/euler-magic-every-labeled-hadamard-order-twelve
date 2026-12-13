# Codex audit queue, phase 6ac (note 34; continues 6ab items 121-126)

127. Theorem 34.1, Steps 1-3: rank-one constant-diagonal 4x4 symmetric matrices are lambda s s^T with s a sign vector
     (8 classes); the rank <= 1 locus of phi is a finite union of linear spaces; a curve component is a line carrying a
     single sign class, or the scalar line ker phi. Check that no line mixes two sign vectors.
128. Theorem 34.1, Step 5: Lambda_K is contained in the line via the F0 gradient (e0 is nonzero on s-perp because s has
     four nonzero entries). Dichotomy dim Lambda_K in {1, 2}.
129. Theorem 34.1, Steps 6-9: U0 (codim <= 2), the lifted W inside T, T = W + <P>, P in the radical, pullback along
     W -> U0 preserves codimension, noncompression gives injectivity of Lambda_s -> forms on U0, generic restricted rank
     >= 3 (generic rank K_u >= 7 because R6_u is finite), two irreducible non-proportional quadrics meet in codim 2.
130. Corollary 34.2 (compressing K has rank <= 6, so rank K_u <= 6) and Corollary 34.3 (replaces 33.5; the old rank-7
     step is wrong as stated; confirm note 33's certified frames all had r = 8 so the data stand).
131. Lemma 34.4: finite R6_u iff the binary discriminant Delta(b, c) of the octonion pencil is not identically zero; the
     plane is P(N) through psi (psi need not be injective). Certificate: gcd(f, f') = 1 mod p at integer (b, c).
132. Replays: negctl34.py on census/exceptions.txt.xz (expected: 124,312 g3 false; 2,032 compressed with Delta != 0;
     424 compressed with Delta == 0; 16 not compressed with Delta == 0; Theorem 34.1 applies to none). scan34.py seeds
     1-6 as in logs/A33. commutant.py (440/440 degenerate pencils reducible) is experimental, for Conjecture 34.6.
133. Lean 4 statements only: Step 2 (rank-one constant-diagonal classification) and Lemma 34.4 (=>) and (<=) over R.
134. Note 34 §9: Conjecture 34.6 withdrawn. Replay counterex34.py; check the exact arguments that Delta == 0 in both
     examples (eigenvalue doubling under realification; corank >= 2 of every member preserved by congruence) and the
     direction of the mod-p inequalities (commutant dim mod p >= rational; generated-algebra dim mod p <= rational).
