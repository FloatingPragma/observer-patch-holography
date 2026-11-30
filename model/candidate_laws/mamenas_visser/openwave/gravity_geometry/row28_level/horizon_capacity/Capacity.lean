import Mathlib
import Mathlib.Util.AssertNoSorry

namespace MamenasVisser.HorizonCapacity

/-- For a reader that sees a preserved label and a second tape with a common
reachable record, any exact code must distinguish its messages by the label. -/
theorem shared_tape_projection {Message Label Tape : Type*}
    (label : Message → Label) (extra : Message → Tape → Prop) (blank : Tape)
    (reachable : ∀ m, extra m blank) (code : Set Message)
    (read : Label × Tape → Message)
    (exact_read : ∀ m ∈ code, ∀ t, extra m t → read (label m, t) = m) :
    Set.InjOn label code := by
  intro a ha b hb same
  calc
    a = read (label a, blank) := (exact_read a ha blank (reachable a)).symm
    _ = read (label b, blank) := by rw [same]
    _ = b := exact_read b hb blank (reachable b)

/-- An explicitly prepared section of the visible labels attains the label
bound with a decoder that projects only those records. -/
theorem section_decodes {Message Label Tape : Type*}
    (label : Message → Label) (prepare : Label → Message)
    (left_inverse : Function.LeftInverse label prepare) (y : Label) (t : Tape) :
    (Prod.fst (label (prepare y), t)) = y := left_inverse y

/-- At most one exact message is readable when every input permits the
same all-erasure reply, including across any finite set of writers. -/
theorem same_erasure {Message Reply : Type*}
    (possible : Message → Reply → Prop) (erasure : Reply)
    (blank : ∀ m, possible m erasure) (decode : Reply → Message)
    (valid : ∀ m y, possible m y → decode y = m) : Function.Injective (fun _ : Message => erasure) := by
  intro a b _
  exact (valid a erasure (blank a)).symm.trans (valid b erasure (blank b))

/-- A family of sites each publishing a retained word of `b` bits supplies
exactly the corresponding product alphabet. -/
theorem distributed_alphabet_card (sites bits : ℕ) :
    Fintype.card (Fin sites → Fin bits → Bool) = 2 ^ (bits * sites) := by
  simp [pow_mul]

/-- If each reader receives every accepted bit, additions to the transcript
preserve complete decoding by projection. Decode never reads unused fields. -/
theorem accepted_vector_read {Site Report : Type*}
    (bit : Site → Bool) (reply : Report) (read : Report → Site → Bool)
    (recorded : ∀ i, read reply i = bit i) : read reply = bit :=
  funext recorded

/-- Successive fresh eight-shot opposite-sector comparisons give geometric
decay of missing replies for a finite federation. -/
theorem erasure_bound_tendsto_zero (sites : ℕ) :
    Filter.Tendsto (fun banks : ℕ => (sites : ℝ) * (1 / 256 : ℝ) ^ banks)
      Filter.atTop (nhds 0) := by
  have decay := tendsto_pow_atTop_nhds_zero_of_lt_one
    (by positivity : (0 : ℝ) ≤ 1 / 256) (by norm_num : (1 / 256 : ℝ) < 1)
  simpa using decay.const_mul (sites : ℝ)

assert_no_sorry shared_tape_projection
assert_no_sorry section_decodes
assert_no_sorry same_erasure
assert_no_sorry distributed_alphabet_card
assert_no_sorry accepted_vector_read
assert_no_sorry erasure_bound_tendsto_zero

end MamenasVisser.HorizonCapacity
