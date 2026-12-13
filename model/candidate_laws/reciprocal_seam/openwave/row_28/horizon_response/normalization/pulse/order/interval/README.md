# Can one sender time the return and recover its weight?

**Yes, for the paired electric assay.** The sender reads four
voltage differences on its own link. Those readings determine the
probability that the distant logical pair returned to balance,
without the transmission gain, the field variance or a message
listing which trials were in the code. A free comparison at that
same sender dates the returns at 4 and 6.

The two durations fail an independent test. For **every common
analyser phase**, the two balance records would require a duration
ratio below 1.04 on the [two-turn interpretation](../../turn/TWICE.md).
The first electric returns give 1.5. Even the weakest first response
across this aperture is too large for the tested identification of
these records with the Level 202 clock.

[Replay](read.py) · [Sender readings](record.json) ·
[Independent checks](test_interval.py) · [Scalar proof](Interval.lean)

## Send the answer on the very same comparison

Use [formation 30004791520251](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r3000&id=30004791520251),
Level 202 release `20261203-electric-seams-v1`, run
`level202-r3000`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The archived preparation gives the contacts, initial transfers and
sharp pulse readings. The experiment below is a calculated follow-up
on the closed 27 faces. Use the c5 ground, c4 electric factor and c3
and c6 counting of productive comparisons. Supply a continuing local
record program, prepared banks of copies at the possible terminal
appointments, parking for the bookings, selectable frames and the
[stock routes](../../../../../record_ball/recovery/vacuum/ray/transfer/README.md#what-produces-the-flag).
Keep the other five transfers fixed.

1. Sender 1597173417 switches the −3 transfer on 71 with 1597173422
   against the matched blank. In separate experiments the receiving
   contact is 51 at Near or 1 at Far. These are the two stations in
   the [earlier reply test](../../../../../record_ball/recovery/vacuum/ray/reply/README.md).
2. Use the [same two visits](../../pair/README.md) in opposite
   colour orders. On a double pass only, exchange the final visitor
   with W across the receiving contact. On the control leave them in
   place. The visitor has charge +1 and W has −3. The extra swap
   writes **−4** on that contact, independently of the visitor's
   colour. The two passing orders have the same field factor.
   Moving the visitor to the other endpoint preserves the logical
   comparison with the corresponding relabelling.
3. The sender reads its outward electric mean at 71 for both arms.
   Subtract the control with the same settings and release. Include
   every trial, including failures and the two orders outside the
   logical code. Repeat for zero through three applications of the
   one quarter-turn gate in the splitter. No measured source
   amplitude is used to command an exposure.

The logical signs remain those of observer 0 at 1597151118 and
1597151113, with the visitors from 1597151106 and 1597150785.
The sending clock belongs to 1597173417. A comparison of the
sender's inferred weight with the home code can be made later.
Identifying the elapsed central time of that code with a sending
clock interval would be a physical premise.

## Why the sender knows the weight

At field value F let

    qⱼ(F) = [1 + Re(iʲ exp(2iF/27))]/2,      Sⱼ = ⟨qⱼ⟩.

On the logical pair a double pass has probability Sⱼ. Both
opposite orders have the same pass amplitude on double success,
so the pair is pure again. The two other orders pass with
probabilities 1 and qⱼ². The four orders start at equal weight.
The unconditional return probability is therefore

    Pⱼ = (1 + 2Sⱼ + ⟨qⱼ²⟩)/4.

For a unit impulse let H be the electric response from the
receiving link back to 71 at the chosen time. The sender reads
Bⱼ = −4H Pⱼ. This follows by linear propagation from the extra
swap, which leaves the magnetic field fixed. Any disturbance due
to reading the flag occurs in both arms and cancels. The same
swap applied without checking success would not give this signal.

Opposite settings have qⱼ₊₂ = 1−qⱼ. The first two quadratures
satisfy (2q₀−1)²+(2q₁−1)² = 1. Hence

    Pⱼ−Pⱼ₊₂ = 3(2Sⱼ−1)/4,         Σ Pⱼ = 19/8,
    2Sⱼ−1 = (19/6) (Bⱼ−Bⱼ₊₂) / Σ Bⱼ.

The [Lean proof](Interval.lean) verifies the cancellation. The sum
also gives H = −2 Σ Bⱼ /19. No individual assignment to the code,
field distribution or path length enters the decoder. All four
settings must share the same transfer and preparation. Changing
one gain breaks the test.

## Which return does the sender date?

The sender looks for the first change in B₁−B₃ between live and
blank, using the separate banks. If the outgoing and return
responses are A and H, the change on the first front is

    3 H V sin(−2A/9),      V = exp(−2 Var(F)/729).

It vanishes if either leg has zero response. The earliest possible
return is twice the first age n, since both directions have the
same transfer polynomial. At that time the only possible split
is n out and n back. The zero phase of the blank is checked in
the [terminal calibration](../../../../../record_ball/recovery/vacuum/ray/transfer/ground/README.md).
For the other contrast, the change in B₀−B₂ is
3 H V (1−cos(2A/9)) = 6 H V sin²(A/9). The replay uses the
squared sine to retain the small difference and checks both
expressions against direct subtraction on the original starts.
Only the measured means enter the weight decoder.

The same sender has an independently prepared undisturbed
[71 comparison](../../returns/README.md#an-independent-watch-at-s)
starting on release. At the first returned change, read that
watch's signed mean relative to idle. Only its value goes to the
age decoder. In the control hold the pass flag for one or two
more advances before the reply swap. This leaves its charge change
and the pass statistics intact.

| Receiver | First sender change | Watch at return | Decoded ages at waits 0,1,2 | S₀ | S₁ |
|---|---:|---:|---|---:|---:|
| Near 51 | −0.0001004710 | −3329/2187 | 4,5,6 | 0.99439146 | 0.50135636 |
| Far 1 | −0.0000012402 | −487262/177147 | 6,7,8 | 0.99432205 | 0.49984932 |

The extra two waits at Near reproduce the undelayed Far watch
reading. Blocking the feedback removes both returns. The decoder
distinguishes each indicated age from all alternatives through
3,000 at the watch tolerance of 10⁻⁶. This tests one supplied
coupling to the field step.

For mean errors ε = 10⁻¹⁰ in the reply experiment the first-change
threshold 10⁻⁷ allows 8ε for the subtractions. For each Sⱼ the
error is bounded by

    (19/12)(4+8·6/19) ε / (|Σ Bⱼ|−8ε).

This is below 8 × 10⁻⁸ on both links. The precision is a sensitivity
requirement. The archive contains no such feedback measurements.

## No common analyser phase fixes the duration ratio

The [clock implication](../../turn/TWICE.md#why-the-two-returns-suffice)
requires the central interval in curvature units to be L = −log S.
The plain setting gives L = 0.00562432 and 0.00569414. Consider
even an arbitrary common rotation of the analyser. For each station
write S = (1+V cos θ)/2. The two measured components 2S₀−1 and
2S₁−1 fix the vector of length V, which rotates with the setting.
Using the error bounds above, the two vectors have lengths below
0.989 differing by less than 0.00015, and angular separation below
0.0032 radian. The calculation bounds the angle by the absolute
determinant divided by the positive dot product.

Since −log S ≥ 1−S, the derivatives of log L in V and θ have
absolute values bounded by 2/(1−V²) and 1/√(1−V²) respectively.
The latter uses 1−V²+V² sin² θ ≥ 2√(1−V²) V |sin θ|.
It follows that the difference in log L is below 0.036.
The duration ratio in either direction must be less than 26/25.

On a common positive linear calibration, if a nonnegative part
of each measured interval is an apparatus delay, the Far delay
must exceed the Near delay by **at least 1.84 free comparisons**.
Indeed 6−d_F ≤ (26/25)(4−d_N). A common added delay cannot fix
the ratio. A distinct unmeasured delay could. The supplied model
excludes booking time from both counts and assigns no independently
measured duration to it.

## Could a much weaker first impulse work?

Hold the chart fixed. Take each single strict opening separately
and every other registered electric contact. This includes even
contacts without a demonstrated terminal routing. Write C for
the seam by face incidence, M = CᵀC, D = 6I−M and gᵢ for row i
of C. For distinct contacts i,j the first response at age n is

    Hₙ[j,i] = −gⱼ Dⁿ⁻¹ gᵢᵀ / 9ⁿ

when the displayed numerator is the first nonzero one. The free
recurrence gives a polynomial in CCᵀ with leading coefficient
(−1/9)ⁿ. All lower terms vanish by induction at that contact.
With 27 faces, Cayley–Hamilton proves silence at all ages if the
first 27 numerators vanish. The [independent test](test_interval.py)
also steps the original field with integers.

Of 1,152 ordered cases, 692 are silent. The 460 nonzero first
responses have ages 1 through 12. The weakest is 130 to 188
with |H| = 6/9¹². It is also the latest. Even allowing an unknown
blank phase, the norm of the two opposite-setting changes is
6 V |H sin(H/9)|. On the declared ground it exceeds 0.6 H².
These are bounds on the ideal response. No sensitivity to the
weakest contacts is claimed.

Consider the conditional identification of one balanced return
with at most 2n proper ticks of duration τ, with K = Λ/3 in
the regular vacuum. Then Λ(c_light τ)² ≥ 3 [−log S/(2n)]².

* **Paired assay on c5.** A responding row touches at least one
  face. The [variance formula](../clock/README.md#why-the-second-sign-is-different-on-71)
  gives 9/√8 ≤ Var(F) < 16 since 0 < M ≤ 12I, the row has one
  or two entries of unit magnitude and the spectral measure
  of CCᵀ at that row has first moment at most two. Thus
  0.95 < V < 120/121, and S and 1−S exceed 1/242 for every
  phase. This gives Λ(c_light τ)² > **8.89 × 10⁻⁸**.
* **Removing all blank noise.** Even if a perfectly quiet field
  is granted, with zero offset and the plain gate, the natural
  mark from the impulse is S = cos²(H/9). Then −log S ≥ (H/9)².
  The exact aperture minimum gives Λ(c_light τ)² above
  **1.61 × 10⁻⁴⁹**. This idealization does not describe a
  single trial on the fluctuating ground.
* **Combining two independent trials.** The
  [two-copy comparison](../../../../../record_ball/recovery/vacuum/detector/README.md)
  motivates asking about a joint refusal. On one logical trial
  the probabilities of double pass, first failure and second
  failure are S, (1−S)/2 and (1−S)/2. Any nonconstant deterministic
  decision on two such records loses at least the smallest joint
  atom. On c5 this is greater than 1/484². In the ideal plain
  case each single atom is at least (H/9)²/8 by |sin x| ≥ |x|/2
  on this range. Allow even 48 ticks in series. The respective
  lower bounds are **2.37 × 10⁻¹⁴** and **3.06 × 10⁻¹⁰⁰**.
  These bounds grant the selected event a balanced interpretation.
  A failure need not restore any coherent pair.

For the [declared Planck tick](../../../../../../../CLOCKS.md)
the Level 202 proposal is ΛℓP² about 2.80 × 10⁻¹²². The results
exclude the tested assignments, including first-front attenuation
and any deterministic combination of the two specified independent
flags at the stated duties. Additional samples, a different field
history, phase cancellation by another apparatus or a much longer
physical duty lie outside these bounds. The first electric change
alone has no established identity with the prompt optical interval
between these balanced cuts.

From the repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/horizon_response/normalization/pulse/order/interval
m=model.candidate_laws.reciprocal_seam.openwave.row_28.horizon_response.normalization.pulse.order.interval
.venv/bin/python -B -m "$m.read" | diff - "$d/record.json"
.venv/bin/python -B -m pytest -q --runxfail -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Interval.lean")
~~~
