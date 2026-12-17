import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Abel

/-! Preserving a squared loss when changing the tested vector. Both creation
and contraction are linear on the underlying real spaces. -/
noncomputable section
namespace Yang
variable {V W : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
  [NormedAddCommGroup W] [InnerProductSpace ℝ W]

def loss (T : V →ₗ[ℝ] W) (s : ℝ) (x : V) := s*‖x‖^2 - ‖T x‖^2

theorem loss_split (T : V →ₗ[ℝ] W) (s : ℝ)
    (bound : ∀ x, ‖T x‖^2 ≤ s*‖x‖^2) (x y : V) :
    loss T s (x+y) ≤ 2 * loss T s x + 2 * loss T s y := by
  have a := parallelogram_law_with_norm ℝ x y
  have b := parallelogram_law_with_norm ℝ (T x) (T y)
  have d := bound (x-y)
  rw [map_sub] at d
  unfold loss
  rw [map_add]
  linarith [congrArg (fun t : ℝ => s*t) a]

theorem transfer (T : V →ₗ[ℝ] W) {η ξ : ℝ}
    (hη : 0 ≤ η) (bound : ∀ x, ‖T x‖^2 ≤ (1+η)*‖x‖^2)
    (A u : V) (unit : ‖A‖ = 1) (close : ‖u-A‖^2 ≤ 2*ξ)
    (size : 1-‖u‖^2 ≤ 2*ξ) :
    1-‖T u‖^2 ≤ 2*(1-‖T A‖^2)+η+6*(1+η)*ξ := by
  have a := loss_split T (1+η) bound A (u-A)
  rw [show A+(u-A)=u by abel] at a
  unfold loss at a
  rw [unit] at a
  have b := mul_le_mul_of_nonneg_left close (by positivity : 0 ≤ 1+η)
  have c := mul_le_mul_of_nonneg_left size (by positivity : 0 ≤ 1+η)
  linarith [sq_nonneg ‖T (u-A)‖]

theorem locate {G A p : V} {Δ δ η : ℝ}
    (hG : ‖G‖^2 ≤ 1+η)
    (hA : ‖A‖ = 1) (hp : ‖p‖ = 1)
    (v : @inner ℝ V _ G p = 1-Δ) (w : @inner ℝ V _ G A = 1-δ) :
    δ ≤ 2*Δ + η/2 + ‖p-A‖^2 := by
  have a := parallelogram_law_with_norm ℝ (G-p) (p-A)
  rw [show G-p+(p-A) = G-A by abel] at a
  have b := norm_sub_sq_real G p
  have c := norm_sub_sq_real G A
  rw [v,hp] at b
  rw [w,hA] at c
  linarith [sq_nonneg ‖G-p-(p-A)‖]

end Yang
