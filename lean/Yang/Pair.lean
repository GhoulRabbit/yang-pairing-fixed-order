import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp

/-! The one-site step in the uniform-measure proof of the subset inequality.
The arguments of rms2 are the three sizes, followed by conditional norms. -/
noncomputable section
namespace Yang

def rms2 (k a b x X : ℝ) := k * X^2 + (a+b) * x^2
def splitSum (k a b x X y Y z Z : ℝ) :=
  (k * X * y + a * x * Y)*z + b * x * y * Z

theorem exact_identity (k a b x X y Y z Z : ℝ) :
    (k+a)*(rms2 k a b x X * rms2 a k b y Y * rms2 b k a z Z -
      (k+a+b)*(splitSum k a b x X y Y z Z)^2) =
    rms2 b k a z Z * ((k+a)*k*a*(X*Y-x*y)^2 + k*a*b*(X*y-x*Y)^2) +
      (k+a+b)*b*((k*X*y+a*x*Y)*Z-(k+a)*x*y*z)^2 := by
  unfold rms2 splitSum
  ring

theorem site_bound {k a b x X y Y z Z : ℝ} (hk : 0 < k) (ha : 0 < a)
    (hb : 0 < b) :
    (k+a+b)*(splitSum k a b x X y Y z Z)^2 ≤
       rms2 k a b x X * rms2 a k b y Y * rms2 b k a z Z := by
  apply sub_nonneg.mp
  apply nonneg_of_mul_nonneg_right _ (by positivity : 0 < k+a)
  rw [exact_identity]
  unfold rms2
  positivity

theorem conditional_balance {k a b x X y Y z Z : ℝ} (hk : 0 < k)
    (ha : 0 < a) (hb : 0 < b)
    (hy : 0 < y+Y) (hz : 0 < rms2 b k a z Z)
    (heq : rms2 k a b x X * rms2 a k b y Y * rms2 b k a z Z =
      (k+a+b)*(splitSum k a b x X y Y z Z)^2) : X = x := by
  have id := exact_identity k a b x X y Y z Z
  rw [heq, sub_self, mul_zero] at id
  have h0 := (add_eq_zero_iff_of_nonneg (by positivity) (by positivity)).mp id.symm
  have h1 := (mul_eq_zero.mp h0.1).resolve_left (ne_of_gt hz)
  have h2 := (add_eq_zero_iff_of_nonneg (by positivity) (by positivity)).mp h1
  have r := (mul_eq_zero.mp h2.1).resolve_left (by positivity)
  have s := (mul_eq_zero.mp h2.2).resolve_left (by positivity)
  have eq1 := sq_eq_zero_iff.mp r
  have eq2 := sq_eq_zero_iff.mp s
  have he : (X-x)*(y+Y) = 0 := by linarith
  exact sub_eq_zero.mp ((mul_eq_zero.mp he).resolve_right (ne_of_gt hy))

end Yang
