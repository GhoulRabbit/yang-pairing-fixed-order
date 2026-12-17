import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Analysis.Complex.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! A dimension-free, rectangular, complex cross Gram inequality.
The columns of A,B in the paper are lists of contracted vectors. -/
noncomputable section
namespace Yang
open Matrix
variable {m n p : Type*} [Fintype m] [Fintype n] [Fintype p]

def hs2 (A : Matrix m n ℂ) : ℝ := ∑ x : n × m, ‖A x.2 x.1‖ ^ 2

theorem trace_expand (A B : Matrix m n ℂ) :
    (Aᴴ * B).trace = ∑ x : n × m, star (A x.2 x.1) * B x.2 x.1 := by
  simp only [Fintype.sum_prod_type, Matrix.trace, Matrix.diag_apply,
    Matrix.mul_apply, Matrix.conjTranspose_apply]

theorem norm_square_trace (A : Matrix m n ℂ) :
    (Aᴴ*A).trace.re = hs2 A := by
  rw [trace_expand]
  simp only [Complex.star_def, ← Complex.normSq_eq_conj_mul_self, Complex.re_sum,
    Complex.ofReal_re, Complex.normSq_eq_norm_sq, hs2]

theorem trace_estimate (A B : Matrix m n ℂ) :
    ‖(Aᴴ*B).trace‖^2 ≤ hs2 A * hs2 B := by
  rw [trace_expand]
  have h := norm_sum_le (Finset.univ : Finset (n × m))
    (fun x => star (A x.2 x.1) * B x.2 x.1)
  simp only [norm_mul, norm_star] at h
  exact (pow_le_pow_left₀ (norm_nonneg _) h 2).trans
    (Finset.sum_mul_sq_le_sq_mul_sq Finset.univ
      (fun x : n × m => ‖A x.2 x.1‖) (fun x : n × m => ‖B x.2 x.1‖))

theorem gram_identity (A : Matrix m n ℂ) (B : Matrix m p ℂ) :
    hs2 (Aᴴ*B) = ((A*Aᴴ)ᴴ * (B*Bᴴ)).trace.re := by
  rw [← norm_square_trace, Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose,
    Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose]
  rw [Matrix.mul_assoc Bᴴ A, Matrix.trace_mul_comm Bᴴ]
  simp only [Matrix.mul_assoc]

theorem hs2_swap (A : Matrix m n ℂ) :
    hs2 (A*Aᴴ) = hs2 (Aᴴ*A) := by
  have t := gram_identity Aᴴ Aᴴ
  rw [Matrix.conjTranspose_conjTranspose] at t
  exact t.trans (norm_square_trace (Aᴴ*A))

theorem cross_gram (A : Matrix m n ℂ) (B : Matrix m p ℂ) :
    hs2 (Aᴴ*B)^2 ≤ hs2 (Aᴴ*A)*hs2 (Bᴴ*B) := by
  rw [gram_identity, ← hs2_swap A, ← hs2_swap B]
  have h := Complex.abs_re_le_norm ((A*Aᴴ)ᴴ * (B*Bᴴ)).trace
  have t := pow_le_pow_left₀ (abs_nonneg _) h 2
  rw [sq_abs] at t
  exact t.trans (trace_estimate _ _)

theorem transition_bound (A : Matrix m n ℂ) (B : Matrix m p ℂ) (C : Matrix n p ℂ) :
    ‖(Cᴴ*(Aᴴ*B)).trace‖^4 ≤ hs2 C ^ 2 * (hs2 (Aᴴ*A)*hs2 (Bᴴ*B)) := by
  have s := pow_le_pow_left₀ (sq_nonneg _) (trace_estimate C (Aᴴ*B)) 2
  rw [← pow_mul, mul_pow] at s
  exact s.trans (mul_le_mul_of_nonneg_left (cross_gram A B) (sq_nonneg _))

end Yang
