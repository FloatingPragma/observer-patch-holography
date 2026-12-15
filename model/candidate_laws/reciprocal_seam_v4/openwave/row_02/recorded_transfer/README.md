# What can one distant observer infer from a charge delivery?

**Homes 3 and 5 each predict what the source admits and how much the
recurring action changes.** Two preparations agree on the entire
two-mode reading, the admission rate and the immediate cost. Their later
prices differ by more than .034 radians per matched count in both fields.
Each receiver resolves the difference using its own charge reports.

[Forecast recorded before sampling](PLAN.md) · [Experiment](detector.py) ·
[Reader](read.py) · [Independent checks](test_delivery.py) ·
[Depth and identification of a signal](depth.md) · [First response at fixed depth](front.md)
· [Which comparisons select three directions and one scale?](directions.md)
· [The same order from ordinary monitored returns](monitored.md)

## 2a · What the six observers do

Use the [occupied tree](../../row_26/member_duration.md) of group
4077605815, Level 202 radius 13,952, seed 2026120202, shot 0, release
`20261203-electric-seams-v1`, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
Local names 0…5 mean offsets 1359201938, 1359201939, 1359201950,
1359203431, 1359201945 and 1359203430 in that order. Local 0 is
distinct from the central observer of the slice. The archive supplies
the addresses and priorities. The counts below come from simulations
on replicas with supplied preparations, enrollments, instruments and
matched visits. Keep the exterior fixed separately at f=0 and f=−1.

* Put three lower labels at 1,4,5. Among 0,2,3 put two uppers and a
  vacancy. Use the three vacancy positions as launch slots. A visits
  02 and 45. B visits 01, 24 and 35. Each home counts continuing writes
  including waits. After A B A B A stop for a supplied joint test.
* Homes 0 and 1 record one bit. Admit exactly vacancy at 0 and lower
  at 1. Preserve coherence within each answer. On admission, either
  park the labels or apply the full 01 exchange with its electric
  write. On refusal do nothing in either setting. Resume at B.
* On fresh copies at each stop, home 3 or 5 records its own lower bit.
  Retain every trial. Compare the send and park frequencies after the
  settings are disclosed. The difference Y includes the refusals,
  whose means cancel. The receiver gets no test flag, launch name,
  action reading or other receiver's data for its forecast.
* In separate trials the source team counts admissions p. For the
  [duration meter](../../row_26/member_duration.md) draw four independent
  integers uniformly from 0 to 2047 and wait their sum in B A sweeps.
  Choose B or A fairly and read just before it. Every link reports
  a coin with probability E²/M where M is its largest squared field
  on this sector. Weight by M/108. Read the odd sign on each active
  exchange with weight π/2. Equivalently sample each sign at its
  active visit with weight π/4. Use separate copies. Score zero on
  refusals. Call the difference of the weighted means q. Report q/p.

## What a receiver predicts

Calibrate each field and receiver on three sharp launches and all six
equal pairs of slots with relative phase 1 or i. Supply the pilot flags
and action scores. Use the receiver's 64 contrasts to predict p, q/p
and four further contrasts at local counts 67, 79, 97 and 127 after
the booking. Each prediction uses a separate terminal sample for
comparison. The ten tests per field include the [six depths and
weights](depth.md), two phase twins and the pair below. The calibration
and design pilot used the nominal model. The independent count draws
test the forecast within that model.

Both predicted intervals intersect the independent admission and price
intervals in all 40 comparisons. All 160 later comparisons agree. Halving
the exchange rate in every visit before and after the booking preserves
the words, routing, fields and permutation rule. Every changed history
fails the original calibration test. The pilot inspected noiseless
responses before sampling. The quoted intervals include count error in
the pilot and the test, with ideal settings.

| f | Launch | Admission | Direct q/p | Home 3 | Home 5 |
|---:|---|---:|---|---|---|
| 0 | minus | .046549 | [−.04654, −.04646] | [−.04688, −.04612] | [−.04688, −.04613] |
| 0 | plus | .046549 | [−.00457, −.00450] | [−.00490, −.00417] | [−.00489, −.00418] |
| −1 | minus | .046243 | [−.08548, −.08540] | [−.08587, −.08501] | [−.08584, −.08504] |
| −1 | plus | .046243 | [−.05136, −.05128] | [−.05173, −.05090] | [−.05170, −.05093] |

Prices in radians per matched count, rounded outwards. Negative means
less action than parking. The readings include the response to switching
the contacts.

## 1 · Why the booking matters

Let W be the amplitude from the three launch slots to the admitted
branch. Every contrast factors through W† X W. A rank r branch can
therefore supply at most r² independent real responses. At launch only
the first slot is admitted. After A, admission picks one output of the
neutral 02 turn. At the next B, home 1 starts with a lower, so admission
requires retaining the vacancy at 0. No second direction enters.
A vacancy starting at 3 first has the route 35, 54, 42, 20 at counts
2, 3, 4, 5. Thus at counts 3 and 4 at most two directions survive.
The computed ranks of W at counts 0 through 5 are 1,1,1,2,2,3. Each
64-count receiver table has ranks 1,1,1,4,4,9 at numerical tolerance
10⁻¹⁰ in each field. At five the smallest pilot singular value exceeds
.0025, well above the count error bound below.

After the booking the changed record can first reach home 5 at count
four and home 3 at five. The first B revisits 01, then 02, 24, 45
and 53 can carry the change. Earlier differences vanish. A signal in
an ensemble at these counts does not identify a particular lower or
a proper travel time.

### What unbooked charge measurements miss

For each of the 20 lower configurations average coherently over its
three possible vacancy slots. The 20 uniform vectors span a reducing
subspace. The fields depend only on the lowers, each exchange bijects
the three slots to the three slots of the resulting configuration,
and any lower-bit test acts as a scalar within each triple. Thus the
subspace and its complement are preserved even in a sequence of
ordinary lower-bit tests with outcomes controlling later visits.
Their cross terms drop out of every such history and the mean action.
A vacancy test can distinguish the slots.

Use the [uniform unit vector s and relative basis Q](../../row_26/response_ranges.md).
Write T(v)=i(vsᵀ−svᵀ). Let a,b be the traces of W†W against T of
the two columns of Q. In each field choose the unit vector
u=Q(−b,a)ᵀ/√(a²+b²) from the nominal admission pilot. Use

    ρ± = I/3 ± T(u)/4.

The eigenvalues are 1/12, 1/3 and 7/12. Both diagonals are uniform,
Q†ρ±Q=I/3 and the admission difference vanishes by construction. The
ordinary charge histories therefore agree. After the joint test the
predicted prices separate. Even the full two-mode comparison with its
weight and the admission rate cannot predict this price on all launches.

### Which work enters the comparison?

On admission the leaf at 1 fixes the 01 field at −f. Sending changes
only this field to −f−3. The next live matching includes 01 and its
exchange terms commute with the send. The immediate cost per admission
is therefore (9+6f)/108, respectively 1/12 and 1/36. It is the same
for both preparations. Multiply by six for the model's bridge work units.

Each visit preserves the expectation of its own generator. Just before
visit j the mean therefore equals the initial B mean plus the sum of
the changes ⟨H_next−H_previous⟩ at all intervening switches. Subtract
the two arms and average over the detector stops. This accounts for
the difference between the immediate and later costs on the released
system. It leaves the external controller, preparation, flag and reset
costs unmeasured.

As a check, use U=A B and D=(H_B+B†H_A B)/2 in the post-booking order.
In the sweep eigenbasis the finite mean multiplies entry ij of D by
the fourth power of the average of (λⱼ/λᵢ)ⁿ over one uniform draw.
The direct geometric sum and binary averaging agree on each arm.
Twice the Frobenius distance to the equal-phase projection is below
10⁻⁶ in both panels. This bounds the additional error if comparing the
finite price to the conserved mean per admission.

**2b · Rest energy.** Three lowers are present on both arms throughout.
Adding μ per lower to each visit generator adds 3μ times the identity.
It changes no outcome and cancels in q/p. This comparison cannot
identify an absolute addition energy. It also leaves spatial spin,
exchange of identified particles, a calibrated proper clock and an
energy reference across different inventories open.

[Count bounds and the depth test](depth.md) · [Row 02](../README.md)

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_02.recorded_transfer
python -B -m "$m" --raw
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m"
~~~
