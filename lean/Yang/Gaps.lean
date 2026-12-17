import Yang.Pair

/-! Finite inequalities at the end of the two limiting arguments.
The normalization is by the proposed norm in even degree, and by the
leading squared norm in odd degree. No asymptotic hypotheses are implicit. -/
namespace Yang

theorem quantified {g r α s θ b : ℝ}
    (unit : α^2+r^2=1) (ha : 1-b ≤ α) (ht : 0 ≤ θ)
    (cross : g ≤ α*(1-s^2)+θ*r*s) :
    (1/2-θ/2)*r^2+(1-b-θ/2)*s^2 ≤ 1-g := by
  have p := mul_nonneg ht (sq_nonneg (r-s))
  have q := mul_le_mul_of_nonneg_right ha (sq_nonneg s)
  linarith [sq_nonneg (1-α)]

theorem even_gap {g r α s θ : ℝ}
    (unit : α^2+r^2=1) (ha : 1/2 ≤ α) (hr : 0 ≤ r) (hs : 0 ≤ s)
    (small : θ ≤ 1/2) (cross : g ≤ α*(1-s^2)+θ*r*s) :
    (r^2+s^2)/4 ≤ 1-g := by
  have p := mul_le_mul_of_nonneg_right small (mul_nonneg hr hs)
  have q := mul_le_mul_of_nonneg_right ha (sq_nonneg s)
  linarith [sq_nonneg (r-s), sq_nonneg (1-α)]

theorem odd_gap {g t u d e c f : ℝ}
    (ht : 0 ≤ t) (hu : 0 ≤ u) (tu : t^2 ≤ 1/8) (uu : u^2 ≤ 1)
    (hd : 3/4 ≤ d) (he : e ≤ 1/16) (hc : c ≤ 1/16) (hf : f ≤ 2)
    (split : g ≤ t^2*(1-u^2)*e + (1-t^2)*(1-u^2)*d + 2*t*u*c + t^2*u^2*f) :
    (t^2+u^2)/4 ≤ d-g := by
  have a : 0 ≤ 1-(1-t^2)*(1-u^2) := by
    nlinarith [mul_nonneg (sq_nonneg t) (sub_nonneg.mpr uu)]
  have h1 := mul_le_mul_of_nonneg_left hd a
  have h2 := mul_le_mul_of_nonneg_left he (mul_nonneg (sq_nonneg t) (sub_nonneg.mpr uu))
  have h3 := mul_le_mul_of_nonneg_left hc (by positivity : 0 ≤ 2*t*u)
  have h4 := mul_le_mul_of_nonneg_left hf (by positivity : 0 ≤ t^2*u^2)
  have h5 := mul_le_mul_of_nonneg_right tu (sq_nonneg u)
  linarith [sq_nonneg (t-u), sq_nonneg u, sq_nonneg t]

theorem zero_errors {g d x y c : ℝ}
    (hc : 0 < c) (loss : c*(x^2+y^2) ≤ d-g) (att : d ≤ g) :
    x=0 ∧ y=0 ∧ d=g := by
  have a : x^2+y^2 ≤ 0 := nonpos_of_mul_nonpos_right (loss.trans (sub_nonpos.mpr att)) hc
  have b : x=0 := by nlinarith [sq_nonneg y]
  have e : y=0 := by nlinarith [sq_nonneg x]
  rw [b,e] at loss
  exact ⟨b,e,by linarith⟩

end Yang
