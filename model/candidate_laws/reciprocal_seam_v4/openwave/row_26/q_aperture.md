# One source pilot calibrates six local variance tests

**2a · A price-matched AB transfer fixes the gain of each aperture.**
Two magnetic reports on the scored release then predict the entropy
slope of each listener's first informative electric answer. Using one
common weighting of the two incident face energies instead fails even
at two equal-weight receivers on the same write.

[Readings](q_aperture.json) · [Calculation](q_aperture.py) ·
[Separate field replay](test_q_aperture.py) · [Variance at Q](q_variance.md)

## Measure the gains without fitting entropy

Use the [Q release](q_release.md), Level 202 r3000, seed 2026120202,
shot 0, release `20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups. Prepare calibration copies of sharp AD
with the compensating positive at L instead of E. Park the field.
Enable AB alone for two visits, or leave it parked. The lower and
positive exchange with electric reading −2 → +2. The squared price
is unchanged so [two visits](free_return.md) give the swap with
certainty. Use CD (+2 → −2) alone and both together as controls.
All other material contacts are isolated. Start the free field at
zero magnetic flux from each sharp terminal record with charges held.

The scored copies keep the positive at E. Run BC then AB and CD, and
keep all four sharp outcomes AD, AC, BD, BC. Each listener counts free
field writes from handoff. Add 1597170000 to each address. The last
two listeners share a home. Leave the neutral clock contact parked.

| Listener | Link | Write | 81 × pilot change AB, CD, both | 81 × scored readings |
|---|---|---:|---|---|
| Q | 7412→7456 | 1 | −18,18,0 | 0,18,−18,0 |
| BK | 7784→7787 | 1 | −36,−36,−72 | −81,−117,−117,−153 |
| S | 7766→7767 | 2 | −2,2,0 | −20,−18,−22,−20 |
| R | 7741→7743 | 2 | −2,−2,−4 | −15,−17,−17,−19 |
| C* | 7413→7458 | 2 | −4,4,0 | 0,4,−4,0 |
| D* | 7413→7415 | 2 | 2,−2,0 | 0,−2,2,0 |

Call the AB and CD gains a and b. Linearity predicts the four
electric answers relative to AD as (0,b,a,a+b) regardless of a
fixed exterior. The sign control matters. Cancellation at S and
reinforcement at R distinguish which two words give the middle letter.
In particular one AB pilot alone calibrates spacing, while the CD check
determines the sign of the slope without using the scored trit.

At that write the neighbouring face teams compare M = (b₊/A₊ − b₋/A₋)/3,
where b₊ and b₋ are integrated magnetic readings and A₊ and A₋ are
registered weights. On any pair of words the previous electric reading
was identical. The update therefore gives ΔE = ΔM between copies.
The same identity holds for each pilot against parked AD.

For two independent copies at the same preparation take the mean of
(ΔM/a)²/2. This predicts the variance of the normalized trit without
reading E on those copies. At the uniform reference this variance and
the trit entropy in bits have the same derivative, namely
−(b/a) δp for p = Pr(AC or BD). Indeed both derivatives count the
change in the two outer probabilities since the trit mean is centred
and the reference probabilities are ¼,½,¼. This applies to arbitrary
word perturbations, including changes in the two sign populations.

A fixed affine calibration cancels when gain and score use the same
display. The two magnetic channels still require relative calibration.
With absolute error η per M reading, including on the AB pilot, the
error in ΔM/a is at most 6η/(2/81−2η) since its true magnitude is
at most two. For η ≤ 1/810 this is below ½. The signed electric
alphabet with known centres needs error below 1/81. Frequency
uncertainty remains separate. Doubling gain only on the pilot
quarters the inferred variance.

## A material control at the same stop as Q

BK already gives R's letter at write one. Across the [nine background
choices](q_weights.md) and the extra control below, each of the six
listeners' readings changes only by a word-independent offset. This
preserves the calibration when both copies have the same background.
The absolute field still matters for releasing matter.

On separate copies, freeze after that first write. Enable BK alone
for two visits if its electric record is −2. On every other reading
wait twice. Ask whether K received a lower. This is a supplied local
trigger. Keep all trials in the denominator. On DE only AD has an
integer BK reading and the two stocks there are identical positives.
The [tree interface](../../dynamics.py#L59) requires an
integer internal field. Rounding other values into a release would
change the experiment.

Instead load −1 or −5 turns on the oriented ED face (index 2) on DE
before the material preparation. Both circulations preserve charges,
all three active fluxes and the initial BK reading of −2.

| Turns | 9 × first BK readings | Trigger | K receives a lower | Rate on the balanced p family |
|---|---|---|---|---:|
| −1 | −10,−14,−14,−18 | BC | BC | (1−p)/2 |
| −5 | −14,−18,−18,−22 | AC, BD | BD | p/2 |

The occupied lower at B and positive at K have exterior sums (−1,−1).
The exchange takes −2 to +2 with equal price. On AC the exterior sums
are (3,−1), both stocks are positive colour 1 and the same release
leaves them unchanged. Individual exterior links may be fractional.
The receipt checks the internal field and frozen sums. On the exact
prepared menu an error below 1/18 separates −2 from every other
tested input. Without that menu a finite resolution cannot certify
integrality. DL, IV and V reproduce the −1 trigger. The equal-total
II and IV thus have identical centred BK data but different admission
to the probe. Before the free field write every word would pass the
trigger and K's lower rate would be ½ for every p.

## Why the aperture matters

Instead take half the [full local energy](face_balance.md) of the
difference between independent copies. At the uniform reference the
slopes per unit p on the forward and reverse faces are as follows,
in units χ/6561. The column V is 6561 times the raw electric variance
slope. The four write-two comparisons all have face weights (1,1).

| Listener | Forward | Reverse | V | Required bits |
|---|---:|---:|---:|---:|
| Q | 4212 | 324 | 324 | 1 |
| BK | −2592 | −2754 | −1296 | −1 |
| S | 900 | 80 | 4 | 1 |
| R | 818 | −2 | −4 | −1 |
| C* | 1780 | 10 | 16 | 1 |
| D* | 874 | 1780 | 4 | 1 |

For any common nonnegative face coefficients the predicted S slope
plus 40 times the R slope is nonnegative. The targets give −39.
One error is at least **39/41 bit**, attained on this pair by weighting
the reverse face alone by 1/41. The bound survives reversing either
orientation and adding earlier nonnegative weights. Both earlier face
pairs give (162,0).

Even signed common coefficients on these two faces **and** V at the
reported stop cannot work. Adding S and R and subtracting S from D*
eliminates both V and the target. The remaining face rows (1718,78)
and (−26,1700) are independent. The minimum absolute determinant over
all independent reversals is 77228. Thus both face coefficients vanish.
V alone then predicts four times the D* response at C* for identical
entropy slopes. Word-independent offsets cannot change a derivative.

**2b · Scope.** The gains are measured on different copies with
supplied isolation, clock stops and registered apertures. These tests
compare a particular local stress prescription with an aperture
calibration. More spatial terms or other time kernels remain open.
Neither the variance identity nor the exclusion fixes a proper
three-volume, a physical area response or its gravitational strength.

Replay with `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_aperture`.
