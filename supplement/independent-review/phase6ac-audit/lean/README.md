# Item 133 · Lean 4 statements only

[Note34.lean](Note34.lean) defines the requested propositions. The module typechecked and leanchecker replayed its definitions. **No theorem is proved in this module.** No result is postulated, and none of the computational claims is imported as a premise.

* **RankOneClassification** expresses Step 2 over the reals. Fixing the first sign to +1 makes the sign representative unique. The nonzero common diagonal entry is the scalar. **EightSignClasses** gives the cardinality of this normalized sign type.
* **R6** represents each projective coefficient triple by setting its first nonzero coordinate to one. It applies the rank test to the shifted octonion matrix. This uses the coefficient plane identified with the net by (F1). No injectivity assumption is made on the octonion projection. In particular a nonzero coefficient tuple yielding the zero matrix is retained.
* **delta** is mathlib's characteristic-polynomial discriminant evaluated on a real linear combination of the two real symmetric matrices. **DeltaNonzero** requires one nonzero evaluation at a real projective parameter. Over the infinite field of reals this expresses nonvanishing of the binary polynomial.
* **FiniteImpliesNonzero** starts with finiteness on real points. **NonzeroImpliesFinite** concludes finiteness on complex points, which is what the geometric argument needs. In both cases the pencil itself is real. **SimpleSpectrumCriterion** states both biconditionals together. These statements include no claim that every complex symmetric matrix is diagonalizable.

## Reproduction

Use Lean 4.32.2, mathlib revision 905b95818eb32af7874a58b427f50c1711a5e96c and the prebuilt Git checkouts in [dependencies.txt](dependencies.txt). Set MATHLIB_DIR to the mathlib checkout and MATHLIB_DEPS to the directory containing the eight companion checkouts if it differs from mathlib's .lake/packages. LEAN_BIN can point to the toolchain bin directory if outside the usual elan layout.

From this directory run

~~~sh
python3 -I -B check.py
~~~

The [driver](check.py) checks revisions and compiles an isolated source copy using the existing build products. It runs leanchecker and an importing module with axiom queries for all eleven named declarations. The [typecheck record](typecheck.log) lists only propext, Classical.choice and Quot.sound. No network or dependency update is needed.
