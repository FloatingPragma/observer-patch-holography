# How far could a signal go in one continuing record?

**Two senders can cancel unknown delays specific to the sender and the relay.** Four round trips on the Level 4 guide give one proposed length per mean endpoint tick if those are the only delays. Allow one tick of additional delay variation across partners and the length lies between .75 and 1 in light-travel units. The upper bound needs only causal propagation, a known wait and the proposed flat placement. A delay paid per link defeats the lower bound.

[Experiment](crossed_echo.py) · [Rates](crossed_echo.json) · [Independent checks](test_crossed_echo.py) · [Energy calibration](../row_26/outer_mass.md)

## 2a · Separate a reply from a coincidence

Use the [Level 4 guide](../row_26/shared_relays.md) on 291–290–481–483–480, numbered 0 through 4. Keep the balanced exterior, the same charge at each site and both active contacts per visit. The receipt pins the release and [earlier preparation](first_answer.md). Use fresh copies, calibrated local tests and continuing records including waits. These are prepared simulations. The local writes, sample times and causal relay electronics are supplied.

1. Either endpoint sends a tag or a blank independently of the preparation. Agree on one of twelve colour rays uniformly before each trial. Replace the sender's colour by that ray or by a uniform colour. Launch at the first active visit, age zero for 291 or one for 480.
2. On a path of d links leave the outward leg undisturbed. At elapsed d the relay checks the agreed ray once. Keep hits and misses. After **one more continuing record** replace its colour. With the reply enabled send the ray on a hit and the blank on a miss. With the reply disabled always send the blank. Choose this setting locally, independently of the launch.
3. On each of the d returning contacts the holder passing the signal back asks whether it has the agreed colour just before contact. Keep both answers without feedback. At elapsed 2d+1, test that colour at the original sender. No trials are selected on the earlier results.

Write F for the relay hit difference, tag minus blank. At the sender subtract the disabled rate from the enabled rate and then subtract the blank-launch difference from the tagged one. In either direction the resulting C satisfies

    C = (2/3) 2⁻ᵈ F.

Indeed, for each fixed launch and relay answer, changing the reply changes no other site's marginal. At the relay the difference in match probability is 2/3 on a hit and zero on a miss. The [binary question](contact_ruler.md) removes the exchange cross term in the next match probability even with arbitrary earlier correlations. At the first reachable stop each contact therefore passes half the difference to the next site. No reply choice can affect the sender sooner, by contact order. The earliest relay test is likewise at the first possible outward influence. This identifies two causal legs statistically. An individual hit does not establish a transit time.

| Source | 3 records | 5 records | 7 records | 9 records |
|---|---:|---:|---:|---:|
| Correlated reference R | .111111 | .027778 | .006868 | .001727 |
| ψ or conjugate ψ | .111111 | .034722 | .016493 | .004991 |
| Blind half mixture W of R and ψ | .111111 | .031250 | .011681 | .003359 |
| Monochrome U | .111111 | .013889 | −.003472 | −.002604 |

Both senders give these contrasts. Their signs survive .0001 error per raw probability plus rounding, with .000401 total error. A relay on the three-link W trial sending the tag every time it is enabled still gives a return of 1/12 on each launch but C vanishes. This control rejects an independent reply. The conjugates give different [recognition times](first_answer.md) but the same C.

The detector can also go blind. The three-link outward differences from 291 on ψ and U are exactly 19/96 and −1/24 by the integer pullback in the test. Mixing four parts ψ and nineteen U gives zero. Asking the same binary questions along the outward leg restores C = 1/144, at the cost of disturbing it. We use no timing bound on a missing reply.

## 2b · A ruler with one held comparison

Try the flat reference placement of the [mass comparison](../row_26/outer_mass.md). Take the five stations at rest on a line, with adjacent proper spacing L and light speed one. Assume the probes preserve this calibration. Give the endpoints steady proper tick durations τ₀,τ₄ and mean τ. They need no common clock origin. For a geometry based on the reference, apply the timing test on R. The other preparations check the detector. They do not establish a common flat metric.

**Upper bound.** The two longest trips include a full local tick at the opposite endpoint between its decision and reply. With no faster path or unaccounted signalling, 8L ≤ 9τ₀−τ₄ and 8L ≤ 9τ₄−τ₀. Thus

    L ≤ τ − (5/8)|τ₀−τ₄|.

No identification of the first matching bin with a physical arrival is needed. This uses both outward and return dependence, stable proper intervals and the proposed separation of the endpoints.

**Cancel station delays.** For endpoint i and interior relay j let Tᵢⱼ be the measured round-trip record interval, including all service time. Separate the minimal direct travel budget from the excess,

    Tᵢⱼ = (2|i−j|+1)τᵢ = 2|i−j| L + sᵢ + rⱼ + eᵢⱼ.

Allow arbitrary fixed sender overhead sᵢ and relay delay rⱼ, including the wait. Any direction dependence, jitter, material propagation slower than light, different paths or unequal arrival fractions must also be accounted for. Assume the remaining delays eᵢⱼ have range at most ξτᵢ across the three relays for each sender. This is an extra physical bound. No signal amplitude sets it.

Write Hⱼ = T₀ⱼ−T₄ⱼ. Then H₃−H₁ = 8τ from the readings and differs from 8L by at most 2ξτ. Consequently L/τ ≥ 1−ξ/4. This four-trip comparison needs only the separation 2L between 290 and 483 on the ordered line. The upper bound uses the full length 4L.

**Hold out 481.** The same delay model requires |H₁+H₃−2H₂| ≤ 4ξτ. The observed combination is zero. As a control let 481 wait four extra records only on the trial from 291. The W return contrast remains 1/32 at the new stop, nine. H₂ increases by 4τ₀. With equal clocks this fails the ξ = 1 test if the extra wait is unreported.

**Sharpness and limit.** Take equal aligned clocks. For any 0 < z ≤ 1 spend z ticks in flight and 1−z in storage on every hop. This timing assignment preserves every record boundary, including each relay decision and the deliberate wait. It gives L/τ = z and residual range 4(1−z) ticks over the three interior relays. Both endpoints of the [.75,1] interval are attainable at ξ = 1. Without an independent limit on the variation, arbitrarily small z is possible. A held midpoint alone misses this proportional storage.

If energy is A Q/τ with this same mean tick and the [outer mass calibration](../row_26/outer_mass.md) holds, (L/τ) A = ln(2)/(400π). At ξ = 1 this requires .0005515 < A < .000736. The comparison bounds a proposed calibration. It gives no measurement yet of the overhead range, proper spacing, coupling, gravitational delay or bend. In particular the four probes disturb the guide, and its single shared [field face](../row_26/word_ranges.md) does not distinguish the five addresses as optical locations.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.crossed_echo"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_crossed_echo"
~~~
