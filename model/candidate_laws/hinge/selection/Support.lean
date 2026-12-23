import Facing
import HingeAccess

namespace Crossing.Hinge
/-! One observer predicate in place of exposure weights. On the tagged T.ZX
test X1 is fair, and after X1+ the Z0 return is certain. Both answers after
X1- exclude the two singular cases. The D equations are used only when
their preparation is accessible. -/
theorem two_replies (c s p e m j t q g h w r plus minus : ℝ)
    (txz : 1+p = 1+plus) (complete : plus+minus=1)
    (both : 0<plus ∧ 0<minus)
    (tz : p=c^2) (tx : (1+p)*e=1-p)
    (ty : (1-c*s)*q=s-c)
    (ux : 2*m=(1+p)*e+1-p)
    (uy : 2*p=(1+m)*t+1-m)
    (uz : m=s^2)
    (uj : 2*s=(1+m)*j)
    (postpone : 2*r=(1+s)*m+(1-s)*(-m))
    (joint : 1+w=1+r)
    (facing_rows : w≠1 → w≠ -1 →
      2*g=(1+g)*j ∧ 2*h=(1+h)*q ∧ 2*h=(1+g)*t+1-g) :
    c=3/5 ∧ s=4/5 ∧ plus=9/25 ∧ (1+w)/2=189/250 := by
  have unit : c^2+s^2=1 := by linarith
  have word := active s m w r uz postpone joint
  have ok : ¬ (w=1 ∨ w= -1) := by
    intro pole
    have h0 := (unavailable c s w unit word pole).1
    rw [h0] at tz
    linarith [both.1]
  obtain ⟨dx,dy,dt⟩ := facing_rows (fun h1 => ok (.inl h1)) (fun h2 => ok (.inr h2))
  rcases facing c s p e m j t q g h tz tx ty ux uy uz uj dx dy dt with good | bad
  · rw [good.1] at tz
    rw [good.2] at word
    exact ⟨good.1,good.2,by linarith,contact w word⟩
  · rw [bad.1] at tz
    linarith [both.2]

#print axioms two_replies
end Crossing.Hinge
