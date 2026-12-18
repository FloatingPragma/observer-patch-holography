# Can two reports of one event carry the same clock?

**2a and 2b · A clock comparison across two patches.** On the 5,120-home settlement, stationary pulse clocks transported to opposite transverse addresses agree with the centre to within 0.27% on the five synchronous readings below. The stronger test fails. Two ways of assigning the same joint event to the arms change its inferred clock period by up to **16.27%**. The finite deterministic response predicts this discrepancy.

## Which clock belongs to a pair?

Use the [paired-report proposition](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1381) at equal weights. Each arm labels an event by elapsed count t and longitudinal and transverse readings x,y in calibrated count units. Match s = t+x. The joint time coordinate is T = (t₁+t₂)/2. The longitudinal coordinate is X = (x₁+x₂)/2. Put Y = (y₁+y₂)/2 and Z = (y₁−y₂)/2. The two addresses representing that joint event can change by

    t₁ → t₁ − δ,  x₁ → x₁ + δ,  t₂ → t₂ + δ,  x₂ → x₂ − δ.

The same sum of phases over the open frequency band assigns them one event in the theorem. A calibration must survive this change to be well defined on the quotient. The measurements below test assigned representatives. They do not themselves verify equality of the summed phases over an open band.

Each arm has its own opening pulse, launched at the local address where the return strength will be measured. The two opening marks at different x need not represent one joint event. At age t the local rate is the signed response to the opening pulse relative to a common unit. The local period is its reciprocal. The decoder pays for one joint tick by allocating half a tick to each arm and adding the two durations in common count units. The arithmetic mean of periods follows from this allocation. Equal allocation, the return standard and the matching rule are inputs. No time-dependent amplitude factor enters the decoder.

**A conditional uniqueness test.** Suppose clocks give a common continuous period P(t) at all addresses, and the period paid in this way is independent of the split. Then

    P(T) = [P(T − δ) + P(T + δ)]/2.

Bisection gives linear interpolation at all dyadic fractions and continuity extends it to the interval. Thus P(t) = a + bt. The constant solution includes the direct count clock. The [timelike kernel](CLOCK.md) gives the proportional solution in the smooth field limit, since response is inversely proportional to separation there. For any positive affine period with b nonzero, using that unit on all the paired intervals gives the metric

    (−dT² + dX² + dY² + dZ²)/(a + bT)².

It has de Sitter radius 1/|b| in these units. A period decreasing toward a common terminal mark gives the expanding orientation. This conclusion needs the same unit for lengths. It also needs the paired light cone, which a clock cannot establish on its own.

## Testing the split on recorded responses

The [two pulse panels](paired_data/) use separate thermal preparations on the same load history. Fourteen local launches have orthogonal balanced sign words on sixteen trials per panel. The [reader](transport_clock.py) subtracts the prelaunch reading, applies the [signed spatial aperture](APERTURE.md), and takes the sign-weighted mean divided by launch strength. The two patches have disjoint apertures. Neighbouring sites on each patch can share detector readings. In a linear circuit the other thirteen launch columns cancel in each signed mean by orthogonality. A balanced unused sign column gives root mean square response below 0.000006 against 0.01144 for the launch columns at the sampled ages. The two panels give replication checks. They are too few to estimate narrow confidence intervals.

At ages 18, 22, 26, 30 and 34, use the following site indices from the [acquisition order](paired_acquire.py). The shift δ is two lattice spacings in long-wave light units, 2√6 counts. This spacing is a supplied calibration. Linear interpolation uses actual readings on both sides of each nonintegral age. No new detector event occurs between samples.

| Synchronous sites | Shifted sites | First arm age | Joint depth in count units |
| --- | --- | --- | ---: |
| 0,0 | 1,4 | T − δ | 0 |
| 0,0 | 4,1 | T + δ | 0 |
| 2,3 | 5,6 | T − δ | √18 |
| 3,2 | 6,5 | T + δ | −√18 |

The second arm takes the opposite age shift. The rate-average control averages rates before inversion. The wrong-age control shifts both clocks in the same sense. The table gives root mean square discrepancies relative to the synchronous period across all 20 comparisons per panel. They share data. The noiseless check applies the finite impulse recurrence separately after the records have been read.

| Rule | First | Repeat | Finite prediction |
| --- | ---: | ---: | ---: |
| Mean period | 7.07% | 7.10% | 7.10% |
| Mean rate | 9.10% | 9.13% | 9.13% |
| Wrong age | 19.19% | 19.20% | 19.20% |

The theoretical finite discrepancies differ from the measured mean-period discrepancies by 0.052 and 0.039 percentage points RMS. At age 34 the two nonzero-depth comparisons on the repeat miss by 10.56% and 10.47%. Without spatial averaging 20 of the 40 shifted local readings are nonpositive on each panel. The tests require the full aperture. They are exploratory reanalyses of these receipts.

## Which gains are distinguishable?

On the synchronous section the stationary rate ratios at Z = ±√18 relative to Z = 0 differ from one by 0.11% and 0.12% RMS. The corresponding RMS differences from 1 + (Z/T)² are 3.42% and 3.38%. These compare fixed paired addresses, with no velocity correction. Using a common unit transported by the local arms is consistent with their synchronous records on this domain.

A factor depending on Z would need both transverse labels. A clock built strictly from identical stationary arm periods and an address-blind combination cannot produce it. A subsequent change of units on the joint record can. The readings therefore constrain this particular physical implementation of a clock. They leave [an arbitrary joint gain](CLOCK.md#an-exact-ambiguity-even-after-the-surface-clock-is-chosen) undecided without an independent reason to identify all physical clocks with this construction. The normal translation of two field channels and the paired-report Z also require a separate event correspondence before one can identify them.

## Local short-interval calibration and the time orientation

At counts 10, 16 and 22 separate launches supply the response one count later at each of the fourteen addresses. These local denominators range from 0.0491507 to 0.0491565. Divide each reference response by the corresponding measured denominator before combining periods. The terminal convention reads the same launches at count 40, so the delays are 30, 24 and 18. The opening convention uses the repeat panel launched at zero and reads the three launch ages themselves. Each row shows paired rates relative to its first reading on sites (2,3).

| Reference | Count 10 | Count 16 | Count 22 | Inverse-delay prediction |
| --- | ---: | ---: | ---: | --- |
| Terminal | 1 | 1.2422 | 1.6236 | 1, 1.2500, 1.6667 |
| Opening | 1 | 0.8324 | 0.6169 | 1, 0.6250, 0.4545 |

Over all three stationary pairs and the two later readings, the RMS relative mismatches are 1.86% and 34.49%. The opening test includes the short delay 10 as denominator of the relative rate. For a direct control, use opening responses at delays 30, 24, 18 instead. The mismatch is 1.87%. Across all fourteen addresses and the three matched delays, moving the launch changes the response by 0.066% RMS. The different errors reflect the delay window. The experiment supplies no preference for an expanding orientation. The terminal clock is reconstructed only after its future mark has been received.

A one-count standard on a finite aperture is a detector convention. The [smooth-field argument](CLOCK.md) takes limits before shrinking a timelike interval. It does not warrant treating this one-count reading as exact continuum proper time.

## Replay

Run `.venv/bin/python -m model.candidate_laws.chime_v2.transport_clock` from the repository root. Add `--write` to replace the [saved panel and hashes](clock_data/transport.json). The five input files are in [paired_data](paired_data/). The decoder uses the count receipts, addresses, launch codes and measured positions. The noiseless calculation uses the known recurrence for a separate comparison and changes no readings.
