import Yang.Pair
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.LinearCombination

/-! The exchange of a single unpaired orbital in odd degree.
The weight f stands for the SQUARE of the uniform perpendicular norm. -/
noncomputable section
namespace Yang
open Finset

theorem absorption {p c x y C δ : ℝ} (hc : 0 < c)
    (lower : c*y^2 ≤ p*δ+C*x*y) :
    y^2 ≤ (2*p/c)*δ+(C^2/c^2)*x^2 := by
  have h := mul_le_mul_of_nonneg_left lower hc.le
  rw [show (2*p/c)*δ+(C^2/c^2)*x^2 = (2*p*δ*c+C^2*x^2)/c^2 by
    field_simp
    ring]
  apply (le_div_iff₀ (by positivity : 0 < c^2)).mpr
  nlinarith [sq_nonneg (c*y-C*x)]

theorem occupation {ι : Type*} (s : Finset ι) (w d b : ι → ℝ)
    {A δ : ℝ} (ha : 0 ≤ A) (hd : 0 ≤ δ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (ht : ∑ i ∈ s, w i ≤ 1)
    (hdw : ∑ i ∈ s, w i * d i ≤ 2*δ)
    (hsite : ∀ i ∈ s, b i ≤ A * (δ+d i)) :
    ∑ i ∈ s, w i * b i ≤ 3*A*δ := by
  calc
    _ ≤ ∑ i ∈ s, (A * (δ*w i) + A * (w i*d i)) := by
      apply sum_le_sum
      intro i hi
      have hi' := mul_le_mul_of_nonneg_left (hsite i hi) (hw i hi)
      linarith
    _ = A * (δ*∑ i ∈ s, w i) + A * (∑ i ∈ s, w i*d i) := by
      simp only [sum_add_distrib, mul_sum]
    _ ≤ _ := by
      have l := mul_le_mul_of_nonneg_left ht (mul_nonneg ha hd)
      have r := mul_le_mul_of_nonneg_left hdw ha
      linarith

theorem exchange {ι : Type*} (s : Finset ι) (w b f e : ι → ℝ)
    {A δ g C : ℝ} (hg : 0 ≤ g) (hc : 0 ≤ C)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hb : ∀ i ∈ s, 0 ≤ b i ∧ b i ≤ 1)
    (he : ∀ i ∈ s, 0 ≤ e i)
    (hf : ∀ i ∈ s, f i ≤ C * (e i + g))
    (hbw : ∑ i ∈ s, w i * b i ≤ 3*A*δ)
    (hew : ∑ i ∈ s, w i * e i ≤ 2*δ) :
    ∑ i ∈ s, w i * f i * b i ≤ C*(2*δ+g*(3*A*δ)) := by
  calc
    _ ≤ ∑ i ∈ s, C*(w i*e i+g*(w i*b i)) := by
      apply sum_le_sum
      intro i hi
      have t := mul_le_mul_of_nonneg_right (hf i hi) (mul_nonneg (hw i hi) (hb i hi).1)
      have u := mul_le_mul_of_nonneg_left (hb i hi).2
        (mul_nonneg (mul_nonneg hc (hw i hi)) (he i hi))
      linarith
    _ = C*((∑ i ∈ s, w i*e i)+g*(∑ i ∈ s, w i*b i)) := by
      rw [← mul_sum, sum_add_distrib, ← mul_sum]
    _ ≤ _ := mul_le_mul_of_nonneg_left
      (add_le_add hew (mul_le_mul_of_nonneg_left hbw hg)) hc

end Yang
