# What does it take to force a division across a vacancy?

**Omitting any one exchange cannot force a certain division, however late the terminal check.** Two supplied collective phase pulses can do so on a known pure preparation. Their minimum mean action decreases to zero as the allowed pulse count grows. The same pulse probabilities can also accompany a complete return to the original preparation. A positive breakup energy would have to count something more than this action.

[Calculated comparisons](split_action.json) · [Protocol](split_action.py) · [Checks](test_split_action.py) · [Two-sweep selection](short_selection.md) · [Division detector](singlet_cuts.md)

## 2a · A comparison with every launch included

Use the ten observers 1557806147, 1557806144, 1557804672, 1557804864, 1557804352, 1557806464, 1557806848, 1557806851, 1557806850 and 1557806862 in path order. Park 1557806145 on the left. The Level 202 radius 7,904 wiring comes from release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups with zero exterior, parked faces, live electric writes and matched continuing records, including waits. Count A, B, C, D in order. Keep the same signed inventory throughout.

Prepare the first [short selection](short_selection.md) on each guide. At any predetermined stop, the gap detector asks for an interior vacancy with a nonempty colour singlet on each side. This includes a lone weak fragment. Keep the five colour directions when all six positives are on one side, and just the product of alternating determinants when there are three on each side. All other cases fail. The resulting projector S has rank 1,440. This is one check per fresh copy. It allows recapture before the check and says nothing about subsequent escape.

Write r for the probability of **rejecting** division in the free control at that same stop. The first two rows use the previous [all-time overlap bound](short_selection.md#one-independent-check-gives-bounds-at-every-age). The others use the [two-line bounds](singlet_cuts.md) for any mixture or superposition of the two calibrated lines at any stop. Those calibrations remain premises.

| Preparation | Free r above | Division after one omission or pulse below | Omitted full turns needed for certainty, continuous budget above | Two-pulse action for certainty above |
|---|---:|---:|---:|---:|
| Selected N | .642 | .980 | 1.183 | .355 |
| Selected P | .611 | .988 | 1.142 | .330 |
| Low pair N | .967 | .679 | 1.767 | .901 |
| Low pair P | .972 | .665 | 1.785 | .928 |

## 1 · What an omitted visit can change

Take the angle between pure rays to be arccos of absolute overlap. For a mixed input keep the same purification in both runs. Put θ = arcsin √r. The angle from the free terminal vector to the nearest certain split is θ by orthogonal projection onto S, extended by identity on any reference. Even reaching a division probability of 1−δ takes angle at least max(0, θ−arcsin √δ), by the triangle inequality.

A single omitted contact keeps its electric wait. The two visit generators differ by (π/2)P with P the odd projector for the signed exchange including its write. Follow both continuous exponentials from 0 to 1 in the relative frame of the held visit. Its relative generator is the unitary conjugate of that difference. Ray speed is the norm of the derivative perpendicular to the ray, hence the standard deviation of the relative generator. The latter is at most π/4 since P is binary. This proof allows electric detuning. The interpolation is a proof about the endpoint gates, without attributing a clock to the interpolation. Free visits before or after preserve the comparison. Thus one omission leaves division probability at most

    cos²(θ−π/4) = 1/2 + √[r(1−r)]      for r ≥ 1/2.

More generally, for prescribed suppression fractions between zero and one of the odd coefficient, sum them over contacts and integrate over each unit visit. Call the result L. The triangle inequality for perpendicular derivatives gives angle at most πL/4, requiring L ≥ 4θ/π for certainty. Fractions are a supplied intervention. The full-omission test needs no fractional hardware. In the receipt omit each contact once in its first sweep, one omission per run. At count eight all eighteen division rates are between .004 and .017.

## 2a · Exact control cost in a specified apparatus

Allow n extra pulses exp(−iπP/2) at prearranged boundaries. Each P can be any supplied binary projector on the signed guide. It may compare a coherent superposition of all layouts and writes. No pointers are kept between pulses and no preparation is selected by its outcome. The angle coefficient matches the odd term of a visit. The freedom to choose a collective projector goes beyond the native contacts.

On fresh equivalent launches replace pulse j by a yes/no test of P after the preceding pulses. Call the yes frequency pⱼ. Count action A = (π/2) Σ pⱼ in radians using this specified positive generator and zero on the no branch. No term for building or switching the analysers is included.

The pulse changes the ray by angle dⱼ satisfying cos dⱼ = |1−(1+i)pⱼ|. Thus dⱼ ≤ π/4 and

    pⱼ ≥ f(dⱼ),      f(d) = (1−√cos(2d))/2.

The function is increasing and convex on [0,π/4] by concavity of the positive square root and of cos(2d) there. Transport each pulse to the final frame by the remaining free gates. Their successive angles sum to at least θ. Jensen's inequality gives

    nπ/4 ≥ θ,        A ≥ (nπ/4) [1−√cos(2θ/n)].

For approximate success use the smaller required angle above. For n=2 and certainty the right side is (π/2)[1−(1−r)^(1/4)].

**Attainment.** For a known pure free endpoint x take the shortest real arc to Sx/‖Sx‖, or to any split ray if Sx vanishes. Divide the arc into n equal steps of angle d. At each step let u be the planned unit vector and v its forward unit tangent. Set p=f(d), a=−1−i, z=(1+ap)/a. Pulse the ray

    √p u + √(1−p) (z/|z|) v.

The amplitudes along u and v after the pulse have the same phase and magnitudes cos d and sin d. These settings are computed before launch. No trajectory readout enters. Arbitrary such pulses at one boundary suffice. Attainment assumes a known pure input and individually tailored coherent comparisons. It makes no claim of attainment with local holds, a mixed input or unknown amplitudes.

## What the controlled trials distinguish

At launch the first selected N and P preparations give free division rates .009660783 and .006993159. Apply the pulses before A. A separate control reverses every second step back along the same arc. Each pⱼ is identical between arms. The forward route gives a certain division and the reverse control restores the free input exactly, including interference.

| Guide | A, 2 pulses | A, 8 pulses | A, 64 pulses | Next four-count response D, control | D, divided |
|---|---:|---:|---:|---:|---:|
| N | 1.07833 | .21408 | .02661 | 2.14436 | 4.73572 |
| P | 1.11655 | .21841 | .02714 | 2.03987 | 4.67678 |

Measure [D](finite_threshold.md) separately from the terminal detector. Sum the four pre-visit means of squared cuts divided by 108 and π/2 times each active odd frequency, excluding the parked constant. The increase exceeds 2.58 on both guides. It is an immediate duration response. Its later value can change under free visits.

There is also a comparison with a **conserved** reading. Start instead on any known pure low-pair input. A certain gap division is a complete cut, so the [full-inventory stationary comparison](slot_floor.md) requires an increase of mean F above .184 N or .061 P. Yet even θ=π/2 takes less than .031 pulse action with 64 settings, and the minimum tends to zero as πθ²/(4n). A alone cannot supply that increase on a one-for-one ledger. This conclusion uses the earlier spectral error assumptions. No controller work, asymptotic dissociation, absolute rest mass or identification of either baryon follows.

## Precision and replay

Divide frequencies and squared readings by one billion. The visit columns are free, divided and return control after 64 pulses. Absolute error .00005 on each squared mean and each odd rate moves a difference of D by less than .0015. An error ε on each pulse frequency moves A by at most nπε/2. Exact certainty is an ideal implication. With initial vector error η and per-pulse unitary operator error ξ, the missed weight of the ideal forward preparation is bounded by (η+nξ)² by telescoping before projection. Finite trials can only test a tolerance. No count precision or physical duration of an added pulse is assumed.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.split_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_split_action"
~~~
