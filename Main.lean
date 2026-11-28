import Mathlib.NumberTheory.Zsqrtd.GaussianInt
import Mathlib.RingTheory.Coprime.Basic
import Mathlib.Tactic.NormNum

/-! An explicit primitive Fermat-Catalan triple in the Gaussian integers. -/

namespace GaussianCatalan

def a : ℤ := 24216156455
def b : ℤ := 26823
def w : ℤ := 1451071247740792

def X : GaussianInt := ⟨w, -w⟩
def Y : GaussianInt := ⟨0, b⟩
def Z : GaussianInt := ⟨0, a⟩

theorem equation : X ^ 2 + Y ^ 7 = Z ^ 3 := by
  apply Zsqrtd.ext <;> norm_num [X, Y, Z, a, b, w, pow_succ]

theorem exact_norms :
    X.norm = 4211215532040037903928041574528 ∧
      Y.norm = 719473329 ∧ Z.norm = 586422233453038167025 := by
  norm_num [X, Y, Z, a, b, w, Zsqrtd.norm_def]

theorem norms_gt_one : 1 < X.norm ∧ 1 < Y.norm ∧ 1 < Z.norm := by
  rw [exact_norms.1, exact_norms.2.1, exact_norms.2.2]
  norm_num

private theorem not_isUnit_of_one_lt_norm {z : GaussianInt} (h : 1 < z.norm) :
    ¬ IsUnit z := by
  intro hu
  exact (ne_of_gt h) ((Zsqrtd.norm_eq_one_iff' (by decide : (-1 : ℤ) ≤ 0) z).mpr hu)

theorem nonunits : ¬ IsUnit X ∧ ¬ IsUnit Y ∧ ¬ IsUnit Z :=
  ⟨not_isUnit_of_one_lt_norm norms_gt_one.1, not_isUnit_of_one_lt_norm norms_gt_one.2.1,
    not_isUnit_of_one_lt_norm norms_gt_one.2.2⟩

/-- The real and imaginary parts of `X` and the imaginary parts of `Y` and `Z` are nonzero. -/
theorem nonreal : X.re ≠ 0 ∧ X.im ≠ 0 ∧ Y.im ≠ 0 ∧ Z.im ≠ 0 := by
  norm_num [X, Y, Z, a, b, w]

/-- Bézout identities in the Gaussian integer ring. -/
theorem pairwise_coprime : IsCoprime X Y ∧ IsCoprime X Z ∧ IsCoprime Y Z := by
  refine ⟨⟨⟨-3505, -3505⟩, ⟨0, -379227135169927⟩, ?_⟩,
    ⟨⟨7010633504, 7010633504⟩, ⟨0, 840176988863337⟩, ?_⟩,
    ⟨⟨0, 3874873933⟩, ⟨0, -4292⟩, ?_⟩⟩
  all_goals
    apply Zsqrtd.ext <;> norm_num [X, Y, Z, a, b, w]

theorem reciprocal_signature :
    (1 : ℚ) / 2 + 1 / 7 + 1 / 3 = 41 / 42 ∧ (41 : ℚ) / 42 < 1 := by
  norm_num

theorem primitive_gaussian_fermat_catalan :
    X ^ 2 + Y ^ 7 = Z ^ 3 ∧
      (1 < X.norm ∧ 1 < Y.norm ∧ 1 < Z.norm) ∧
      (¬ IsUnit X ∧ ¬ IsUnit Y ∧ ¬ IsUnit Z) ∧
      (IsCoprime X Y ∧ IsCoprime X Z ∧ IsCoprime Y Z) ∧
      ((1 : ℚ) / 2 + 1 / 7 + 1 / 3 = 41 / 42 ∧ (41 : ℚ) / 42 < 1) :=
  ⟨equation, norms_gt_one, nonunits, pairwise_coprime, reciprocal_signature⟩

end GaussianCatalan

#print axioms GaussianCatalan.equation
#print axioms GaussianCatalan.exact_norms
#print axioms GaussianCatalan.norms_gt_one
#print axioms GaussianCatalan.nonunits
#print axioms GaussianCatalan.nonreal
#print axioms GaussianCatalan.pairwise_coprime
#print axioms GaussianCatalan.reciprocal_signature
#print axioms GaussianCatalan.primitive_gaussian_fermat_catalan
