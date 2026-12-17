import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Inference from calibrated sign moments and end ranges. Terminal
transition probabilities, signs and the compatible trials are the
measured inputs. The preparation mixture is fixed across stops. -/
namespace ReciprocalSeamV4.Meetings

/-- The product of independent switches carries the product of the two
signs. Both single means vanish for either prescribed product. -/
theorem opposite (p q : ℝ) :
    ((p+q)+(p-q)+(-p+q)+(-p-q))/4=0 := by ring

/-- Averaging over an independent fair sign cancels a term in which
that sign survives once. This applies to the unpaired preparation sign
in any fixed permutation of letters. -/
theorem cancel (u : ℝ) : (1*u+(-1)*u)/2=0 := by ring

/-- The mixed term in the four conditional receiver means. -/
theorem contrast (k s t j : ℝ) :
    ((k+s+t+j)-(k+s-t-j)-(k-s+t-j)+(k-s-t+j))/4=j := by ring

/-- At the five holders, a,c,e are the AC, CE and AE probabilities. -/
theorem five (a e c : ℝ) :
    (2*(a/4+e/8)-5*(e/4))/16=a/32-e/16+c*0 := by ring

/-- At the seven holders let u=b/√3 and v=b. Spatial displacements
AC, AE, CE and FG from BD are (-u,-v,0), (-u,0,v), (-u,v,0)
and (2u,0,0). Their three differences from AC are independent. -/
theorem volume (u v : ℝ) (hu : 0<u) (hv : 0<v) :
    0 < 3*u * (2*v*v) := by
  have hh : 0 < 2*v*v := mul_pos (by linarith) hv
  exact mul_pos (by linarith) hh

/-- Any common squared-range correction preserving the source tetrahedron
is forced. With raw squared ranges 4u²+h², an ambient three-space
requires subtracting h² on the four comparisons with BD. -/
theorem commonCorrection (u v h x y z k : ℝ) (hu : 0<u) (hv : 0<v)
    (scale : v^2=3*u^2)
    (ac : (x+u)^2+(y+v)^2+z^2=4*u^2+h^2-k)
    (ae : (x+u)^2+y^2+(z-v)^2=4*u^2+h^2-k)
    (ce : (x+u)^2+(y-v)^2+z^2=4*u^2+h^2-k)
    (fg : (x-2*u)^2+y^2+z^2=4*u^2+h^2-k) :
    x=0 ∧ y=0 ∧ z=0 ∧ k=h^2 := by
  have vy : v*y=0 := by linear_combination ac/4-ce/4
  have yz : y=0 := (mul_eq_zero.mp vy).resolve_left (ne_of_gt hv)
  have vz : v*z=0 := by linear_combination ac/2-ae/2-vy
  have zz : z=0 := (mul_eq_zero.mp vz).resolve_left (ne_of_gt hv)
  have ux : u*x=0 := by linear_combination ac/6-fg/6-vy/3-scale/6
  have xz : x=0 := (mul_eq_zero.mp ux).resolve_left (ne_of_gt hu)
  refine ⟨xz,yz,zz,?_⟩
  rw [xz,yz,zz] at fg
  nlinarith

/- Normalized spatial coordinates are (3g-1, c-a, e) with letter
weights in order AC, AE, CE, FG. -/
theorem early (a e c g : ℝ) (hw : a+e+c+g=1) :
    let r := (a+4*e+c)/16
    let s := (a+4*e+c+4*g)/32
    let t := (a+2*e+2*c+2*g)/32
    let G := 8*s-4*r
    let E := (16*r+G-1)/3
    let A := 2-32*t
    G=g ∧ E=e ∧ A=a ∧ 1-2*A-E-G=c-a := by
  dsimp
  exact ⟨by ring, by linarith, by linarith, by linarith⟩

/-- Three predictions from the recovered position. -/
theorem later (a e c g : ℝ) (hw : a+e+c+g=1) :
    4*a+2*e-7*g=2-2*(c-a)-9*g ∧
    6*a-7*e+3*g=3-3*(c-a)-10*e ∧
    44*a+54*e+64*c-7*g=54+10*(c-a)-61*g := by
  exact ⟨by linarith, by linarith, by linarith⟩

/-- Invert the interaction measurements alone. -/
theorem late (g y e : ℝ) :
    let j := (2-2*y-9*g)/256
    let k := (3-3*y-10*e)/512
    let l := (54+10*y-61*g)/2048
    let s := 2-256*j
    let G := (5*s-(2048*l-54))/106
    let Y := (s-9*G)/2
    let E := (3-3*Y-512*k)/10
    G=g ∧ Y=y ∧ E=e := by
  dsimp
  exact ⟨by ring, by ring, by ring⟩

theorem unique (a e c g : ℝ) (hw : a+e+c+g=1) :
    (1-e-g-(c-a))/2=a ∧ (1-e-g+(c-a))/2=c := by
  exact ⟨by linarith, by linarith⟩

/-- At fixed mean centre and layer, the seventh comparison alone
distinguishes a change of mean transverse extent. -/
theorem extent (y e f : ℝ) :
    (3-3*y-10*e)/512-(3-3*y-10*f)/512=5*(f-e)/256 := by ring

set_option maxHeartbeats 1600000 in
/-- Differences of two distributions giving the same measured moments
through seven. Column order AC, AE, AF, AG, CE, CF, CG, EF, EG, FG. -/
theorem ten (a b c d e f g h i j : ℝ)
    (mass : a+b+c+d+e+f+g+h+i+j=0)
    (r2 : f=0)
    (r3 : 2*a+8*b+2*e+f+4*h=0)
    (r4 : 2*a+8*b+16*d+2*e+f+4*g+4*h+8*j=0)
    (r5 : 4*a+8*b+16*d+8*e+3*f+16*g+4*h+8*j=0)
    (r6 : 52*a+8*b-16*c+16*d+4*e+25*f+10*g+28*h+56*j=0)
    (r7 : 48*a+392*b-16*c+112*d+68*e+51*f+12*g+84*h+24*j=0)
    (j5 : -b+c-2*d-h-2*j=0)
    (j6 : 4*a+2*b-3*c+3*d-5*h-3*i-7*j=0)
    (j7 : 12*a-14*b+5*c+49*d+24*f+32*g-5*h-22*i+6*j=0) :
    a=0 ∧ b=0 ∧ c=0 ∧ d=0 ∧ e=0 ∧ f=0 ∧ g=0 ∧ h=0 ∧ i=0 ∧ j=0 := by
  refine ⟨?_,?_,?_,?_,?_,r2,?_,?_,?_,?_⟩
  all_goals linarith

/-- If CF is the midpoint of AF and EF, every test point must obey
the squared median identity. The measured AC ranges violate it. -/
theorem midpoint (a f c e : ℝ) (h : 2*c=f+e) :
    4*(a-c)^2=2*(a-f)^2+2*(a-e)^2-(f-e)^2 := by
  have h' : e=2*c-f := by linarith
  rw [h']
  ring

theorem noMetric (s : ℝ) (pos : 0<s)
    (median : 4*(2*s)=2*(2*s)+2*(4*s)-8*s) : False := by linarith

assert_no_sorry ten
assert_no_sorry midpoint
assert_no_sorry noMetric
assert_no_sorry opposite
assert_no_sorry cancel
assert_no_sorry contrast
assert_no_sorry five
assert_no_sorry volume
assert_no_sorry commonCorrection
assert_no_sorry early
assert_no_sorry later
assert_no_sorry late
assert_no_sorry unique
assert_no_sorry extent
end ReciprocalSeamV4.Meetings
