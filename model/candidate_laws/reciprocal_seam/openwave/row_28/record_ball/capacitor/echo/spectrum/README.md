# Does the second contact see a delayed copy?

**A second tagged return reaches 1360241572 after four free
comparisons.** The first relay took two. Beyond the second relay
a separate receiver reads a mark one comparison later, with a
predictable change of shape. This change rules out a pure delay
and gain for these electric readings, even if the emitter changes
the waveform. A phase comparison has a different ambiguity. The
two launches have different onset times and an exactly real
relative frequency factor.

[Design](DESIGN.md) · [Addresses and readings](record.json) · [Reader](read.py) · [Controls](test_spectrum.py)

## Same charged preparation, different listener

Use [77348–77458, shot 0](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/77348-77458/0),
release `20261203-electric-seams-v1`, run `level202-r7904`, manifest
SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The [charged copy and primer](../README.md) are the same. The
[direction comparison](../direction/README.md) supplies all
inputs. The addresses and opening are archived. The following
measurements are simulations of follow-ups.

Observer 1360241572 exchanges on tap 6, writing −4, or leaves
the contact idle. On separate copies 1360241573 exchanges on tap
7, writing −3. Include both together. The field runs freely after
launch. Compare each listener's signed electric difference from
the unlaunched copy at its own first, second and later free records,
with matching counts under [c3 and c6](../../../../../../SPEC.md).
Use a fresh preparation per reading. Calibrate to electric thirds,
using exact differences of means. The charged and primed gradients
and any common background cancel. The trial with exchanges 4 and
6 together is [silent outside](../direction/README.md#an-invisible-change-even-with-perfect-resolution)
throughout free evolution.

| Launch | Tap 37 at 1360241547, count and first two readings | Tap 68 at 1360241541, count and first two readings |
|---|---|---|
| 6 | 2 · 4/1539, 2108/263169 | 3 · −10/13851, −7892/2368521 |
| 7 | 1 · −1/57, −106/3249 | 2 · 5/1026, 967/58482 |

Tap 68 was selected by index before reading that pair of traces.
It is the first contact with both incident faces in the second
ring. At all earlier counts each difference is zero. For launch 6
the outward magnetic change first reaches the chart's boundary
faces at count 3. Unseen neighbours can first change their
subsequent back reaction at count 5. For launch 7 those bounds
are 2 and 4. No values from outside the chart are used for these
comparisons.

## One extra count and a fixed distortion

Write X, Y for the first two signed samples starting at the first
nonzero reading on 37. At 68 the first nonzero reading is one
count later. The next two values starting there are

    −5 X/18,       −5 (Y + 23 X/15)/18.

This applies to **any** sequence of internal electric launches on
the 13 contacts, provided there is a first nonzero response and
the chart stays fixed. In particular a detour or a shaped pulse
on those contacts cannot remove the 23/15 increase in the ratio of
second to first. A single multiplier and delay would leave this
ratio unchanged. For the two table launches and their sum this
distinction survives absolute errors of 1/20000 on each reported
difference. The tests bound the error of the cross product of the
two pairs and check the onset gaps. This is a required sensitivity,
with no finite trial claim.

**Why the prediction holds.** Number the faces as in the [chart](../../../../../../particles/observer_census/free_field/rest_term/extract.py).
All internal contacts have both faces among 0, 1, 2, 3. Only face
2 (77339) touches a higher index. Let u be the magnetic difference
divided by three times the face area. The change in an electric
difference on tap (a,b) per free record is uₐ − uᵦ. On the exterior
faces j ≥ 4 with no applied current, eliminating the electric
readings gives

    uⱼ(n+1) = 2uⱼ(n) − uⱼ(n−1) + Σₖ mⱼₖ (uₖ(n)−uⱼ(n))/(9 Aⱼ),

where m counts shared contacts and A is the corner count divided
by six. The first input at face 2 is X at time t. Call the next
input Z. For j ≥ 4 set cⱼ = mⱼ₂/(9 Aⱼ). At t+1 the exterior is c X.
At t+2 it is c Z + b X, with b given by applying the displayed
spatial operator including the 2 to c, extending c by zero at face
2. Faces farther out have c = 0 regardless of the completion.

Tap 37 compares faces (2,5) and tap 68 compares (4,18).
The local counts give c₅ = 2/9, c₄ − c₁₈ = −5/18 and
b₄ − b₁₈ = −59/162. Thus Y = X + Z − 2X/9, and the second reading
at 68 divided by its first is 1 + Z/X + 59/45. Subtraction gives
23/15. Neither t nor the waveform at the input was supplied.

## Can tap 37 tag a return?

Use launch 6. After two free comparisons 1360241547 compares the
signed change at 37 with 2/1539. Above that threshold it exchanges
with 1360241544, writing +3. The source has a return coefficient
−1/1539 by a separate reverse replay. The sender's live minus blocked
difference is zero through count 3 and **−1/513 at count 4**. Holding
the exchange for one comparison gives that first change at 5.
Idle and launch 7 do not trigger the reply. At a midpoint decision
the required errors are strictly below 2/1539 on the outgoing
difference and 1/1026 on the return difference. This sharp relay
supplies a matched blank, access to the mean and prompt turnaround.

There is also a [coherent control](../reference/README.md#read-the-return-on-the-senders-clock).
Split at 37 after two records and recombine after one further
record. Keep both orders and read both opposite-setting contrasts
at the sender. The second operation can first affect it at count
5. The complex contrast per unit visibility has magnitude 1/1026.
The ratio between challenge and blank has phase

    −2 × (1/108) × 3 × (4/1539) = −2/13851 radians.

This uses the declared phase coefficient, coherent apparatus,
nonzero contrast and a repeatable phase reference. The result
continues to hold for an unknown common initial mean at count 2.
Copying the intermediate order destroys the contrast. No claim
of single-shot resolution or physical time of a booking follows.

## Why a phase slope can miss the extra count

Let E₆(n), E₇(n) refer to separate launch differences at any tap
touching none of the faces 0, 1, 3. In particular the rule covers
37 and 68. At all n ≥ 1 under free propagation,

    4 E₇(n) + 3 [9 E₆(n−1) − 11 E₆(n) + 9 E₆(n+1)] = 0.

To prove it, let C be the oriented contact by face incidence,
A the diagonal face area, K = C A⁻¹ Cᵀ. For free evolution the
vector of electric differences satisfies
9(E(n+1)+E(n−1)) = (18 I − K) E(n), with E(−1) = E(0) on the
zero magnetic launch. Thus the left side is the response to
−12 times the electric vector e₇ + (7 I − K)e₆, using unit tap
vectors e. This vector vanishes on the specified exterior taps
and has signed circulation Cᵀ equal to (−1,1,0,0,…) because the
two inner faces each share five contacts with face 2 and one
with face 3. That circulation is confined by equal opposite
contributions at both shared faces. No exterior electric reading
can change. The first relay at tap 23 touches face 3 and fails
the rule, providing a control.

For a harmonic component at angular frequency ω per receiver
comparison, the multiplier of launch 6 giving launch 7 is

    −3 (18 cos ω − 11)/4.

Its phase is constant wherever the multiplier is nonzero and
keeps its sign. A sign reversal at the zero is no additional time
of flight. This is a relative statement about those two inputs.
It says nothing about the common phase from face 2 to a receiver.

A finite record needs its endpoints. Put z = exp(iω) and
Sⱼ = Σ Eⱼ(n) zⁿ over n = 1, 2, 3. Multiply the recurrence by
zⁿ and sum. Before dividing S₇ by S₆, add to S₇ the correction

    (27/4) [z E₆(0) − E₆(1) − z⁴ E₆(3) + z³ E₆(4)].

For cos ω equal to 2/3, 11/18 and 1/2, both readers get −3/4,
0 and 3/2 respectively. Omitting the endpoints gives nonreal
ratios in all six cases. This checks a filter on a finite pulse.
It does not establish a free spectral line at a chosen frequency,
a Doppler shift or a clock-rate ratio.

The two free legs establish an extra response time. They leave
the calibrated [light directions and spherical surfaces](../../local/FLIGHT.md)
open. Neither a silent outside reading nor a phase zero identifies
a cosmological horizon.

## Replay

From the research root omit `--full` for offline verification.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.capacitor.echo.spectrum
python3 -B -m "$m.read" --verify --full
python3 -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/capacitor/echo/spectrum
~~~
