import Screen.Z6Descent

/-! Which part of diagonal descent tests a half charge?
The integer y is six times hypercharge, n is twice the weak projection, d
is weak centre parity, and t is colour triality. 6Q = 3n+y in electron
units. The tests concern a single product in this measured representation.
-/
namespace OPH.CentralPowers

open OPH.TraceBalancedKernel OPH.Z6Descent

/-- Check that cubing the diagonal kernel generator tests weak and
hypercharge parity only. Squaring it tests the remaining colour relation. -/
theorem central_split (w : W) :
    (phase (3 • gen) w = 0 ↔ (w.1.val + w.2.2.val) % 2 = 0) ∧
    (phase (2 • gen) w = 0 ↔ (2 * w.2.1.val + w.1.val) % 3 = 0) ∧
    (phase gen w = 0 ↔ phase (3 • gen) w = 0 ∧ phase (2 • gen) w = 0) := by
  revert w
  decide

/-- An invisible order-two action suffices for the thirds lattice, hence
for excluding every odd half, even on products of unknown triality. -/
theorem cube_no_half (n y d : ℤ) (weak : (n-d) % 2 = 0) :
    (y+d) % 2 = 0 ↔ (3*n+y) % 2 = 0 := by omega

theorem exclude_odd_half (n y d : ℤ) (weak : (n-d) % 2 = 0)
    (cube : (y+d) % 2 = 0) (k : ℤ) : 3*n+y ≠ 3*(2*k+1) := by omega

/-- The square alone tests 2(Q+t/3) integral. It permits an odd half on
a colour-neutral product. Combining both subgroups fixes Q mod integers. -/
theorem square_screen (n y t : ℤ) :
    (2*t+y) % 3 = 0 ↔ (3*n+y+2*t) % 3 = 0 := by omega

theorem both (n y t d : ℤ) (weak : (n-d) % 2 = 0) :
    (y+d) % 2 = 0 ∧ (2*t+y) % 3 = 0 ↔ (3*n+y+2*t) % 6 = 0 := by omega

theorem neutral_product (n y t d : ℤ) (weak : (n-d) % 2 = 0)
    (cube : (y+d) % 2 = 0) (sq : (2*t+y) % 3 = 0) :
    (3*n+y) % 6 = 0 ↔ t % 3 = 0 := by omega

/-- A measured one-third electromagnetic response can have either colour
character until a separate colour-sensitive operation is specified. -/
theorem separating_weights :
    phase (3 • gen) (3, 0, 0) = 3 ∧ phase (2 • gen) (3, 0, 0) = 0 ∧
    phase (3 • gen) (2, 0, 0) = 0 ∧ phase (2 • gen) (2, 0, 0) = 4 ∧
    phase (3 • gen) (2, 2, 0) = 0 ∧ phase (2 • gen) (2, 2, 0) = 0 := by decide

end OPH.CentralPowers
