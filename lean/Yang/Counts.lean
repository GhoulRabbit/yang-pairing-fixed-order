import Yang.Pair
import Mathlib.Data.Nat.Factorial.Basic
import Mathlib.Tactic.NormNum
import Lean.Elab.Tactic.Omega

/-! Exact ratios of the squared subset constants, and the parity accounting
of the active sites. A lower-case size always counts pairs, not orbitals. -/
noncomputable section
namespace Yang

def fac (n : ℕ) : ℝ := (Nat.factorial n : ℝ)

theorem fac_pos (n : ℕ) : 0 < fac n := by
  unfold fac
  exact_mod_cast Nat.factorial_pos n

theorem fac_step (n : ℕ) : fac (n+1) = (n+1 : ℝ)*fac n := by
  simp [fac, Nat.factorial_succ]

def value (k a b : ℕ) : ℝ :=
  (fac (k+a) * fac (k+b) * fac (a+b))/(fac k * fac a * fac b * fac (k+a+b))

theorem value_pos (k a b : ℕ) : 0 < value k a b := by
  unfold value
  exact div_pos (mul_pos (mul_pos (fac_pos _) (fac_pos _)) (fac_pos _))
    (mul_pos (mul_pos (mul_pos (fac_pos _) (fac_pos _)) (fac_pos _)) (fac_pos _))

theorem ratio_source (k a b : ℕ) :
    value k a b / value k (a+1) b =
    1 - (k:ℝ)*b/(((k:ℝ)+a+1)*(a+1+(b:ℝ))) := by
  unfold value
  rw [show k+(a+1) = k+a+1 by omega, show a+1+b = a+b+1 by omega,
    show k+a+1+b = k+a+b+1 by omega]
  simp only [fac_step, Nat.cast_add]
  have h1 := fac_pos (k+a)
  have h2 := fac_pos (k+b)
  have h3 := fac_pos (a+b)
  have h4 := fac_pos k
  have h5 := fac_pos a
  have h6 := fac_pos b
  have h7 := fac_pos (k+a+b)
  field_simp
  ring

theorem ratio_order (k a b : ℕ) :
    value k a b / value (k+1) a b =
    ((k:ℝ)+1)*(k+1+(a:ℝ)+b)/(((k:ℝ)+1+a)*(k+1+(b:ℝ))) := by
  unfold value
  rw [show k+1+a = k+a+1 by omega, show k+1+b = k+b+1 by omega,
    show k+a+1+b = k+a+b+1 by omega]
  simp only [fac_step, Nat.cast_add]
  have h1 := fac_pos (k+a)
  have h2 := fac_pos (k+b)
  have h3 := fac_pos (a+b)
  have h4 := fac_pos k
  have h5 := fac_pos a
  have h6 := fac_pos b
  have h7 := fac_pos (k+a+b)
  field_simp
  ring

theorem site_count {k a b e h v u m : ℕ}
    (he : e ≤ 1) (hh : h ≤ 1) (hu : u ≤ (e+h)%2) (hn : u ≤ e+2*v)
    (hv : v ≤ a)
    (hm : (2*k+2*a+2*b+e+h)/2+u = (e+2*v)+(k+(a-v)+m)) :
    m ≤ b ∧ (e=1 → h=0 → m=b → u=1) ∧
    (e=0 → h=1 → v=0 → u=0) ∧ (0<v → 1+(e+2*v) ≤ 4*v) := by
  omega


theorem decrement {k j a b : ℝ} (hk : 0 < k) (hj : 0 < j)
    (hja : j ≤ a) (hab : a ≤ b) :
    k/(2*(k+a)) ≤ k*b/((k+j)*(j+b)) := by
  have ha := hj.trans_le hja
  have hb := ha.trans_le hab
  apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
  have t1 := mul_le_mul_of_nonneg_right (add_le_add_right hja k) (by positivity : 0 ≤ j+b)
  have t2 := mul_le_mul_of_nonneg_left (by linarith : j+b ≤ 2*b) (by positivity : 0 ≤ k+a)
  have t3 := mul_le_mul_of_nonneg_left (t1.trans t2) hk.le
  linarith

theorem geometric_gain (v : ℕ) {t : ℝ} (h : t ≤ 1) :
    (1-t)^v * (1+v*t) ≤ 1 := by
  induction v with
  | zero => simp
  | succ v ih =>
    rw [pow_succ, Nat.cast_succ, mul_assoc]
    have h1 : (1-t)*(1+((v:ℝ)+1)*t) ≤ 1+v*t := by
      nlinarith [show 0 ≤ ((v:ℝ)+1)*t^2 by positivity]
    exact (mul_le_mul_of_nonneg_left h1 (pow_nonneg (sub_nonneg.mpr h) _)).trans ih

end Yang
