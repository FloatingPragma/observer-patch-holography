import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! The local named balance equations of the eight-worker outlet instrument.
All exterior values are allowed to vary separately within the integer premise.
Paying this instrument is not a premise about an electric coupling. -/

namespace OPH.SingleRedemption

def Whole (x : ℝ) : Prop := ∃ k : ℤ, x = k

private lemma plus {x y : ℝ} (a : Whole x) (b : Whole y) : Whole (x+y) := by
  obtain ⟨i, rfl⟩ := a
  obtain ⟨j, rfl⟩ := b
  exact ⟨i+j, by push_cast; rfl⟩

private lemma minus {x y : ℝ} (a : Whole x) (b : Whole y) : Whole (x-y) := by
  obtain ⟨i, rfl⟩ := a
  obtain ⟨j, rfl⟩ := b
  exact ⟨i-j, by push_cast; rfl⟩

private lemma thrice {x : ℝ} (a : Whole x) : Whole (3*x) := by
  have h : 3*x = x+x+x := by linarith
  exact h ▸ plus (plus a a) a

/-- a is the shared T/P boundary value; b, d the outer T and Z contacts;
m₀,m₁, w₀,w₁, y₀,y₁ the remaining six exterior observers. -/
structure Panel (c n t m z p w y : ℝ) (a b d m₀ m₁ w₀ w₁ y₀ y₁ : ℤ) : Prop where
  tLaw : 3*t = c+a+b
  cLaw : 3*c = m+z+t
  mLaw : 3*m = c+m₀+m₁
  zLaw : 3*z = c+n+d
  nLaw : 3*n = p+w+z
  wLaw : 3*w = n+w₀+w₁
  pLaw : 3*p = y+n+a
  yLaw : 3*y = p+y₀+y₁

theorem one_standard {c n t m z p w y : ℝ} {a b d m₀ m₁ w₀ w₁ y₀ y₁ : ℤ}
    (law : Panel c n t m z p w y a b d m₀ m₁ w₀ w₁ y₀ y₁) (ht : Whole t) :
    Whole c ∧ Whole n ∧ Whole p ∧ Whole y ∧ Whole (3*m) ∧ Whole (3*z) ∧ Whole (3*w) := by
  rcases law with ⟨lt,lc,lm,lz,ln,lw,lp,ly⟩
  have hc : Whole c := by
    rw [show c = 3*t-a-b by linarith]
    exact minus (minus (thrice ht) ⟨a,rfl⟩) ⟨b,rfl⟩
  have hm3 : Whole (3*m) := lm ▸ plus (plus hc ⟨m₀,rfl⟩) ⟨m₁,rfl⟩
  have hz3 : Whole (3*z) := by
    rw [show 3*z = 3*(3*c)-3*t-3*m by linarith]
    exact minus (minus (thrice (thrice hc)) (thrice ht)) hm3
  have hn : Whole n := by
    rw [show n = 3*z-c-d by linarith]
    exact minus (minus hz3 hc) ⟨d,rfl⟩
  have hw3 : Whole (3*w) := lw ▸ plus (plus hn ⟨w₀,rfl⟩) ⟨w₁,rfl⟩
  have hp3 : Whole (3*p) := by
    rw [show 3*p = 3*(3*n)-3*w-3*z by linarith]
    exact minus (minus (thrice (thrice hn)) hw3) hz3
  have hy : Whole y := by
    rw [show y = 3*p-n-a by linarith]
    exact minus (minus hp3 hn) ⟨a,rfl⟩
  have hp : Whole p := by
    rw [show p = 3*y-y₀-y₁ by linarith]
    exact minus (minus (thrice hy) ⟨y₀,rfl⟩) ⟨y₁,rfl⟩
  exact ⟨hc,hn,hp,hy,hm3,hz3,hw3⟩

theorem two_standards {c n t m z p w y : ℝ} {a b d m₀ m₁ w₀ w₁ y₀ y₁ : ℤ}
    (law : Panel c n t m z p w y a b d m₀ m₁ w₀ w₁ y₀ y₁)
    (ht : Whole t) (hz : Whole z) :
    Whole c ∧ Whole n ∧ Whole t ∧ Whole m ∧ Whole z ∧ Whole p ∧ Whole w ∧ Whole y := by
  obtain ⟨hc,hn,hp,hy,_,_,_⟩ := one_standard law ht
  have hm : Whole m := by
    rw [show m = 3*c-z-t by linarith [law.cLaw]]
    exact minus (minus (thrice hc) hz) ht
  have hw : Whole w := by
    rw [show w = 3*n-p-z by linarith [law.nLaw]]
    exact minus (minus (thrice hn) hp) hz
  exact ⟨hc,hn,ht,hm,hz,hp,hw,hy⟩

/-- A single determinate reading on the third-unit lattice cannot equal a half. -/
theorem no_half {r : ℝ} (hr : Whole (3*r)) : r ≠ 1/2 := by
  obtain ⟨i,hi⟩ := hr
  intro equality
  have he : (2 : ℝ)*i = 3 := by linarith
  have hz : 2*i = 3 := by exact_mod_cast he
  omega

end OPH.SingleRedemption
