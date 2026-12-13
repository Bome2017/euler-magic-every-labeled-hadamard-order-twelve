import Mathlib.Data.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.Charpoly.Disc
import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.LinearAlgebra.Matrix.Symmetric

/- Note 34, item 133. Statements only. No propositions are assumed or proved here. -/
namespace Note34

abbrev Oct := Matrix (Fin 8) (Fin 8) ℝ

/-- Choose the sign of the first coordinate to quotient by global negation. -/
def NormalSign (s : Fin 4 → ℝ) : Prop :=
  s 0 = 1 ∧ ∀ i, s i = 1 ∨ s i = -1

/-- Step 2 of Theorem 34.1. The common diagonal entry is the scalar. -/
def RankOneClassification : Prop :=
  ∀ M : Matrix (Fin 4) (Fin 4) ℝ, M.IsSymm →
    ((M.rank = 1 ∧ ∀ i, M i i = M 0 0) ↔
     (M 0 0 ≠ 0 ∧ ∃! s : Fin 4 → ℝ, NormalSign s ∧
        ∀ i j, M i j = M 0 0 * s i * s j))

/-- The count of normalized sign representatives in Step 2. -/
def EightSignClasses : Prop :=
  Nat.card {s : Fin 4 → ℝ // NormalSign s} = 8

/-- Normalize the first nonzero coefficient in [a:b:c] to one. -/
def Canonical {k : Type} [Field k] (v : Fin 3 → k) : Prop :=
  v 0 = 1 ∨ (v 0 = 0 ∧ v 1 = 1) ∨ (v 0 = 0 ∧ v 1 = 0 ∧ v 2 = 1)

/-- Projective coefficients are retained even if the octonion projection has a kernel. -/
def R6 (k : Type) [Field k] (ι : ℝ → k) (D A : Oct) : Set (Fin 3 → k) :=
  {v | Canonical v ∧
    ((-v 0) • (1 : Matrix (Fin 8) (Fin 8) k) +
       v 1 • D.map ι + v 2 • A.map ι).rank ≤ 6}

/-- The characteristic-polynomial discriminant, evaluated on the real binary pencil. -/
noncomputable def delta (D A : Oct) (b c : ℝ) : ℝ :=
  (b • D + c • A).discr

/-- Nonvanishing at some projective parameter, with no simple-spectrum search bound. -/
def DeltaNonzero (D A : Oct) : Prop :=
  ∃ b c : ℝ, (b ≠ 0 ∨ c ≠ 0) ∧ delta D A b c ≠ 0

/-- Lemma 34.4, forward. Even finiteness on real points suffices. -/
def FiniteImpliesNonzero : Prop :=
  ∀ D A : Oct, D.IsSymm → A.IsSymm → (R6 ℝ id D A).Finite → DeltaNonzero D A

/-- Lemma 34.4, reverse. Use geometric finiteness for the incidence argument. -/
def NonzeroImpliesFinite : Prop :=
  ∀ D A : Oct, D.IsSymm → A.IsSymm → DeltaNonzero D A → (R6 ℂ (fun x => (x : ℂ)) D A).Finite

/-- The real and geometric formulations of Lemma 34.4 side by side. -/
def SimpleSpectrumCriterion : Prop :=
  ∀ D A : Oct, D.IsSymm → A.IsSymm →
    ((R6 ℝ id D A).Finite ↔ DeltaNonzero D A) ∧
    ((R6 ℂ (fun x => (x : ℂ)) D A).Finite ↔ DeltaNonzero D A)

end Note34
