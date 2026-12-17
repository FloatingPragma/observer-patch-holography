import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! First detections, the free return, and transferable comparisons.
The hypothesis of separation belongs to a calibrated instrument.
A stored phase and an ordinary arrival bit give different tests. -/
namespace ReciprocalSeamV4.PatchTransfer

section Shift
variable {V : Type*}

/-- Keep the whole stopped amplitude. The three bins are ordered
by successive local visits, without assigning elapsed times. -/
def bins (P Q F : V → V) (x : V) : V × V × V :=
  (P (F x), P (F (Q (F x))), P (F (Q (F (Q (F x))))))

def post (P Q F : V → V) (x : V) : V × V × V :=
  (P x, P (F (Q x)), P (F (Q (F (Q x)))))

theorem post_separates {P Q F : V → V} (onto : Function.Surjective F)
    (full : Function.Injective (bins P Q F)) : Function.Injective (post P Q F) := by
  intro a b h
  obtain ⟨x, rfl⟩ := onto a
  obtain ⟨y, rfl⟩ := onto b
  exact congrArg F (@full x y h)

/-- An unknown but common injective relabeling of the three stopped
outputs includes an arbitrary overall phase. It cancels on a shift. -/
def agree (P Q F G : V → V) : Prop :=
  ∃ u : V → V, Function.Injective u ∧
    (∀ x, P (G x) = u (P (F x))) ∧
    (∀ x, P (G (Q (G x))) = u (P (F (Q (F x))))) ∧
    (∀ x, P (G (Q (G (Q (G x))))) = u (P (F (Q (F (Q (F x)))))))

theorem complement {P Q F G : V → V} (onto : Function.Surjective F)
    (full : Function.Injective (bins P Q F))
    (miss : ∀ x y, P (Q x) = P (Q y)) (twice : ∀ x, Q (Q x) = Q x)
    (same : agree P Q F G) (x : V) : Q (G x) = Q (F x) := by
  obtain ⟨u, iu, h0, h1, h2⟩ := same
  apply post_separates onto full
  unfold post
  rw [twice, twice]
  refine Prod.ext (miss _ _) (Prod.ext ?_ ?_)
  · exact iu ((h0 (Q (G x))).symm.trans (h1 x))
  · exact iu ((h1 (Q (G x))).symm.trans (h2 x))

/-- The two independent surveys are compared on the same input names.
Complementary outputs together separate all return readings. -/
theorem twoPatches {P Q R S F G : V → V}
    (onto : Function.Surjective F)
    (one : Function.Injective (bins P Q F)) (two : Function.Injective (bins R S F))
    (miss : ∀ x y, P (Q x) = P (Q y)) (miss' : ∀ x y, R (S x) = R (S y))
    (twice : ∀ x, Q (Q x) = Q x) (twice' : ∀ x, S (S x) = S x)
    (joint : ∀ x y, Q x = Q y → S x = S y → x = y)
    (a : agree P Q F G) (b : agree R S F G) : G = F := by
  funext x
  exact joint _ _ (complement onto one miss twice a x)
    (complement onto two miss' twice' b x)

/-- Changing the phase only on detection leaves the three records
unchanged up to the common phase, for any number of tests of the input. -/
theorem phase {P Q F G u : V → V}
    (inj : Function.Injective u) (p : ∀ x, P (G x) = u (P (F x)))
    (q : ∀ x, Q (G x) = Q (F x)) : agree P Q F G := by
  refine ⟨u, inj, p, ?_, ?_⟩
  all_goals intro x; simp only [q, p]

end Shift

section Records
variable {X Y Z : Type*}

/-- A pair of inverse calibrations intertwines the complete comparison. -/
theorem transfer (a : X → Y) (b : X → Z) (inv : Y → X)
    (left : Function.LeftInverse inv a) (x : X) :
    (b ∘ inv) (a x) = b x := congrArg b (left x)

theorem product (a : X → Y) (inv : Y → X)
    (left : Function.LeftInverse inv a) (f g : X → X) :
    (a ∘ f ∘ inv) ∘ (a ∘ g ∘ inv) = a ∘ (f ∘ g) ∘ inv := by
  funext y
  simp only [Function.comp_apply, left (g (inv y))]

theorem repeated (r : ℕ → ℝ) (a : ℝ) (pos : 0 ≤ a)
    (shrink : ∀ k, r (k+1) ≤ a * r k) (n : ℕ) :
    r n ≤ a^n * r 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    calc
      _ ≤ a * r n := shrink n
      _ ≤ a * (a^n * r 0) := mul_le_mul_of_nonneg_left ih pos
      _ = _ := by rw [pow_succ]; ring

theorem normBalance (r h : ℕ → ℝ)
    (step : ∀ n, r (n+1) + h (n+1) = r n + h n) (n : ℕ) :
    r n + h n = r 0 + h 0 := by
  induction n with
  | zero => rfl
  | succ n ih => exact (step n).trans ih

end Records

/-- PK, PV, then PW and VX. The recovered intermediate comparisons
use only the initial and final signed contributions. -/
theorem middle (p k v w x p' k' v' w' x' j l m n : ℝ)
    (hp : p' = p-j-l-m) (hk : k'=k+j) (hv : v'=v+l-n)
    (hw : w'=w+m) (hx : x'=x+n) :
    j=k'-k ∧ l=v'+x'-v-x ∧ m=w'-w ∧ n=x'-x ∧
    p-j-l=p'+w'-w := by
  exact ⟨by linarith, by linarith, by linarith, by linarith, by linarith⟩

/-- Zero offset of a comparison after a single signed displacement
of amount j along a unit axis from the origin. -/
theorem reflection (d j : ℝ) :
    j = 2*d*j+j^2 ↔ j=0 ∨ j=1-2*d := by
  rw [← sub_eq_zero, show j-(2*d*j+j^2) = j*((1-2*d)-j) by ring,
    mul_eq_zero, sub_eq_zero, eq_comm (a := 1-2*d)]

section FirstHit
variable {K I : Type*} [Field K]

/-- Each nonzero overlap gives the phase equation d_i C_ij = W_ij d_j.
An oriented comparison tree fixes all phases from one reference. -/
theorem phases (root : I) (depth : I → ℕ) (parent : I → I)
    (descend : ∀ i, i ≠ root → depth (parent i) < depth i)
    (c w d e : I → K) (nonzero : ∀ i, i ≠ root → c i ≠ 0)
    (one : ∀ i, i ≠ root → d i * c i = w i * d (parent i))
    (two : ∀ i, i ≠ root → e i * c i = w i * e (parent i))
    (a : K) (start : e root = a * d root) (i : I) : e i = a * d i := by
  suffices ∀ n, ∀ j, depth j < n → e j = a * d j from
    this (depth i + 1) i (Nat.lt_succ_self _)
  intro n
  induction n with
  | zero => intro j h; exact (Nat.not_lt_zero _ h).elim
  | succ n ih =>
    intro j h
    by_cases eq : j = root
    · rw [eq, start]
    · have step := ih (parent j) (Nat.lt_of_lt_of_le (descend j eq) (Nat.le_of_lt_succ h))
      apply mul_right_cancel₀ (nonzero j eq)
      rw [two j eq, step, mul_assoc a, one j eq]
      ring

/-- Apply the common calibration to each input column. -/
theorem sameReturn {V : Type*} (w : V → I → K) (injective : Function.Injective w)
    (scale : K → V → V) (hom : ∀ a x i, w (scale a x) i = a * w x i)
    (c d e : I → K) (x y : V) (a : K) (first : ∀ i, w x i = d i * c i)
    (second : ∀ i, w y i = e i * c i) (tied : ∀ i, e i = a * d i) :
    y = scale a x := by
  apply injective
  funext i
  rw [second, hom, first, tied, mul_assoc]
end FirstHit

/-- If both directions must visit the same two distinct edges,
strict order prevents a transfer in both directions. -/
theorem oneWay {A : Type*} {α : Type*} [LinearOrder α]
    (time : A → α) (a b : A) (forward backward : Prop)
    (outbound : forward → time a < time b)
    (inbound : backward → time b < time a) :
    ¬ (forward ∧ backward) := by
  intro h
  exact lt_asymm (outbound h.1) (inbound h.2)

/-- Total frequency in one component after removing a tree edge.
Other visits preserve it. Its endpoint difference fixes the current. -/
theorem component (p : ℕ → ℝ) (j : ℝ) (t : ℕ)
    (visit : ∀ k, p (k+1) = p k + if k = t then j else 0) (n : ℕ) :
    p n = p 0 + if t < n then j else 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [visit, ih]
    rcases lt_trichotomy t n with h | h | h
    · simp [h, Nat.lt_succ_of_lt h, ne_of_gt h]
    · subst n
      simp
    · have le : n + 1 ≤ t := h
      simp [not_lt_of_ge (Nat.le_of_lt h), ne_of_lt h, not_lt_of_ge le]

theorem crossing (p : ℕ → ℝ) (j : ℝ) (t n : ℕ) (before : t < n)
    (visit : ∀ k, p (k+1) = p k + if k = t then j else 0) :
    j = p n - p 0 := by
  rw [component p j t visit n, if_pos before]
  ring

assert_no_sorry oneWay
assert_no_sorry component
assert_no_sorry crossing
assert_no_sorry phases
assert_no_sorry sameReturn
assert_no_sorry post_separates
assert_no_sorry complement
assert_no_sorry twoPatches
assert_no_sorry phase
assert_no_sorry transfer
assert_no_sorry product
assert_no_sorry repeated
assert_no_sorry normBalance
assert_no_sorry middle
assert_no_sorry reflection

end ReciprocalSeamV4.PatchTransfer
