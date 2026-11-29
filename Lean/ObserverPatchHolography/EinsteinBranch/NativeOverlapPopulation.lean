import ObserverPatchHolography.EinsteinBranch.DarkSector

/-!
Finite native formation and complete joint-record forecasts.

The99-state operator commutators are checked exactly in the source package.
The local branch theorem below checks the native write rule itself. The
matrix identity transfers a final modular reading through its complete
instrument. None of these statements identifies that reading with gravity.
-/

namespace OPH.EinsteinBranch.NativeOverlapPopulation

def double (n : ℕ) : ℕ := if n = 2 then 1 else 0

def first (a b : Fin 3) (c : Fin 2) : ℕ :=
  (a.val + b.val) / 2 + c.val * ((a.val + b.val) % 2)

def second (a b : Fin 3) (c : Fin 2) : ℕ :=
  (a.val + b.val) / 2 + (1 - c.val) * ((a.val + b.val) % 2)

def bornTwo (a b : Fin 3) : ℕ :=
  if Int.natAbs ((a.val : ℤ) - b.val) = 2 then 1 else 0

/-- Each branch of the actual fresh native write converts one ordinary
double into one contrast-two head, or preserves both counts. -/
theorem native_write_inventory : ∀ a b : Fin 3, ∀ c : Fin 2,
    double (first a b c) + double (second a b c) + bornTwo a b =
      double a.val + double b.val := by decide

theorem native_write_load : ∀ a b : Fin 3, ∀ c : Fin 2,
    first a b c + second a b c = a.val + b.val := by decide

/-- A phase or coherent superposition must retain its quantum reference;
this branch identity alone does not define an unread classical history. -/
theorem native_write_squared_load : ∀ a b : Fin 3, ∀ c : Fin 2,
    (a.val : ℤ)^2 + (b.val : ℤ)^2 - (first a b c : ℤ)^2 - (second a b c : ℤ)^2 =
      2 * (bornTwo a b : ℤ) := by decide

theorem initial_double_load_bound : ∀ a : Fin 3, 2 * double a.val ≤ a.val := by decide

/-- A commuting observable is preserved by a delay having a left inverse. -/
theorem conserved_under_delay {R : Type*} [Monoid R] (q u inverse : R)
    (comm : q * u = u * q) (unitary : inverse * u = 1) :
    inverse * (q * u) = q := by
  rw [comm, ← mul_assoc, unitary, one_mul]

/-- Commutation survives the composition of two admitted operations. -/
theorem conserved_under_composition {R : Type*} [Monoid R] (q u v : R)
    (hu : q * u = u * q) (hv : q * v = v * q) :
    q * (u * v) = (u * v) * q := by
  rw [← mul_assoc, hu, mul_assoc, hv, ← mul_assoc]

/-- The two owners allocate a half-head at a boundary. Ordinary census and
the independently retained double current determine that regional change. -/
theorem regional_conversion (a b a' b' c c' insideA insideB : ℝ)
    (inventory : a' + b' + c' = a + b + c) :
    ((insideA + insideB) / 2) * (c' - c) =
      (insideA * a + insideB * b) - (insideA * a' + insideB * b') +
      (insideA - insideB) * ((a' - a) - (b' - b)) / 2 := by
  have h := congrArg (fun z : ℝ => (insideA + insideB) * z) inventory
  nlinarith [h]

/-- Summing retained regional comparisons gives a full preparation-history
forecast. A double transported into or out of the region is counted. -/
theorem regional_history (ordinary heads flux : ℕ → ℝ)
    (step : ∀ n, ordinary (n+1) + heads (n+1) = ordinary n + heads n + flux n) :
    ∀ n, heads n - heads 0 = ordinary 0 - ordinary n + ∑ i ∈ Finset.range n, flux i := by
  intro n
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ]
    linarith [step n]

theorem zero_primordial_cap (initialDouble finalDouble head load : ℝ)
    (balance : finalDouble + head = initialDouble) (positive : 0 ≤ finalDouble)
    (initial : 2 * initialDouble ≤ load) : 2 * head ≤ load := by linarith

/-- This bound additionally supplies the isolated energy-to-mass dictionary
ordinary48/head≤33 and no uncounted initial head population. -/
theorem isolated_energy_cap (head load headMass : ℝ)
    (positive : 0 ≤ head) (mass : headMass ≤ 33) (count : 2 * head ≤ load) :
    headMass * head ≤ (11/32 : ℝ) * (48 * load) := by nlinarith

theorem primordial_requirement (initialHead load extraMass : ℝ)
    (supply : extraMass ≤ 33 * (initialHead + load / 2))
    (need : (639/500 : ℝ) * (48 * load) ≤ extraMass) :
    (3737/2750 : ℝ) * load ≤ initialHead := by linarith

/-- Pull back the exact same modular observable through a finite native
instrument. Its states remain an audit representation of record statistics. -/
theorem instrument_pullback {m n : Type*} [Fintype m] [Fintype n]
    (a : Matrix m n ℂ) (rho : Matrix n n ℂ) (k : Matrix m m ℂ) :
    (k * (a * rho * a.conjTranspose)).trace =
      ((a.conjTranspose * k * a) * rho).trace := by
  calc
    _ = ((k * a) * rho * a.conjTranspose).trace := by simp only [Matrix.mul_assoc]
    _ = (a.conjTranspose * (k * a) * rho).trace := Matrix.trace_mul_cycle _ _ _
    _ = _ := by simp only [Matrix.mul_assoc]

/-- Complements and every retained tag participate in the same sum. -/
theorem complete_instrument_pullback {m n ι : Type*} [Fintype m] [Fintype n]
    (tags : Finset ι) (a : ι → Matrix m n ℂ) (rho : Matrix n n ℂ) (k : Matrix m m ℂ) :
    (∑ i ∈ tags, (k * (a i * rho * (a i).conjTranspose)).trace) =
      ∑ i ∈ tags, (((a i).conjTranspose * k * a i) * rho).trace := by
  apply Finset.sum_congr rfl
  intro i _
  exact instrument_pullback (a i) rho k

/-- Exact finite quantum entropy bookkeeping on the declared common support.
The supplied logarithms are identified with the calibrated reference and
source in the analytic instrument proof. This retains the relative-entropy
deficit rather than replacing a finite contrast by its first variation. -/
theorem quantum_entropy_identity {n : Type*} [Fintype n]
    (rho sigma logRho logSigma : Matrix n n ℂ) :
    -(rho * logRho).trace.re + (sigma * logSigma).trace.re =
      ((rho - sigma) * (-logSigma)).trace.re -
        (rho * (logRho - logSigma)).trace.re := by
  simp only [Matrix.sub_mul, Matrix.mul_neg, Matrix.mul_sub, Matrix.trace_sub,
    Matrix.trace_neg, Complex.sub_re, Complex.neg_re]
  ring

/-- A finite dual decoder carries uncertainty of each actual joint reading.
This is the bound used for Pauli and preparation-tag population forecasts. -/
theorem joint_record_error {ι : Type*} (readings : Finset ι)
    (w observed forecast error : ι → ℝ)
    (bounds : ∀ i ∈ readings, |observed i - forecast i| ≤ error i) :
    |(∑ i ∈ readings, w i * observed i) - ∑ i ∈ readings, w i * forecast i| ≤
      ∑ i ∈ readings, |w i| * error i := by
  rw [← Finset.sum_sub_distrib]
  calc
    _ ≤ ∑ i ∈ readings, |w i * observed i - w i * forecast i| :=
      Finset.abs_sum_le_sum_abs _ _
    _ = ∑ i ∈ readings, |w i| * |observed i - forecast i| := by
      apply Finset.sum_congr rfl
      intro i _
      rw [← mul_sub, abs_mul]
    _ ≤ _ := Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (bounds i hi) (abs_nonneg _)

assert_no_sorry native_write_inventory
assert_no_sorry native_write_squared_load
assert_no_sorry conserved_under_delay
assert_no_sorry conserved_under_composition
assert_no_sorry regional_conversion
assert_no_sorry regional_history
assert_no_sorry zero_primordial_cap
assert_no_sorry isolated_energy_cap
assert_no_sorry primordial_requirement
assert_no_sorry instrument_pullback
assert_no_sorry complete_instrument_pullback
assert_no_sorry quantum_entropy_identity
assert_no_sorry joint_record_error

#print axioms native_write_inventory
#print axioms regional_conversion
#print axioms regional_history
#print axioms instrument_pullback
#print axioms quantum_entropy_identity
#print axioms joint_record_error

end OPH.EinsteinBranch.NativeOverlapPopulation
