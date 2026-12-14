# Does the entropy of the active pair track its work?

**The two holders can change their joint entropy while keeping the
mean price of the returning contact fixed.** This holds separately at
each of two Level 4 junctions. On one variation the [whole guide
entropy](opposite.md) has zero slope, yet the pair has a negative slope
on both junctions. At 4653–4645 the mean price rises on that variation.

[Two-copy rates](local_entropy.json) · [Simulation](local_entropy.py) ·
[Independent reduction and error bounds](test_local_entropy.py)

## Compare just the two holders

Use the [same preparations and visits](opposite.md#use-the-same-reference-for-both-tests)
on the two [quiet templates](quiet_stars.md), release
`20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
These are simulated follow-ups with the balanced field, fixed exterior,
parked faces and controller supplied. At count 4 the controller may
record one electric bit without feedback. The fair mixture of symmetric
and alternating inputs has recording probabilities (½+t,½−t) in the
opposite variation and (½+t,½+t) in the control. The pair receives
neither the hidden choice nor the pointer.

Stop immediately before 01 returns at count 6 on 4182–4188 or 15
returns at count 5 on 4653–4645. Each holder counts its own continuing
records from release including waits. Include both stocks and their link
in the register. Retain **every individual boundary reading** in the
[seat orientations](relay.md#what-comes-from-the-sphere), 02,14,03,15
or 14,01 respectively. All other exterior readings are fixed. Merging
equal outward sums changes this register.

* Record those cuts and the unordered pair of stock labels without
  recording their order. Call this joint label b and its probability w.
  The complementary holders and boundary determine b because each copy
  has the same total inventory. Within b there are at most two orders.
  The endpoint balance fixes the internal field for each order.
* Repeat on **two independently randomized copies** at identical t.
  Only on matching labels exchange the complete two-holder records
  coherently between copies, including the internal field. Measure the
  odd sign of this exchange. It preserves each boundary and inventory.
  Record a mismatch as zero contribution to every matched-odd rate.
  Divide by all attempts. This supplied analyser acts after the flight.
* On separate single copies read the active exchange sign as in
  [the work test](opposite.md). Its odd rate o gives the work slope
  π times the difference o(+¼)−o(−¼) in radians per count. The full
  electric distribution stays fixed under these interventions.

## Why the two-copy result suffices

Let B be the unnormalized local block with trace w, padding by a zero
if only one order is available. The probability d of b twice **and**
an odd result is (w²−tr B²)/2 = det B. Thus the total purity is
Σ(w²−2d). Matching alone occurs with probabilities .06506045 and
.15453438. Conditioning on a match would change the result.

In each block w is constant and B is affine in t. The bit commutes
with the intervening turns, so a block with just one possible bit
cannot change. Following both stay and exchange at every visit gives
82 and 19 possible blocks. Only 10 and 9 respectively have both bit
values. Their rates are listed individually, with labels 0 for a
vacancy, 1–3 for colours and 5 for a lower. Divide rate and decoded
entries by 10¹². The remaining matched-odd probability is listed once.

The entropy here is that of the joint boundary and pair register in
nats. Its eigenvalue probabilities in each block are (w±g)/2 where
g = √(w²−4d). Since d is quadratic, d′ = 2[d(+¼)−d(−¼)] exactly.
With g evaluated at t=0, the contribution to the entropy slope is

    d′ log[(w+g)/(w−g)] / g.

Every varying block has 0 < g < w. The same slope is the Shannon
entropy differential of a fixed measurement in the reference eigenbasis
of each block. Indeed only the diagonal variations enter the trace
against the logarithm of the reference. The reconstruction uses the
label-resolved rates. Total purity alone would lose information.

## Test each junction separately

Write H for the mean active price and S for the pair entropy. The two
columns of the derivative matrix are the opposite and control variations.
The determinant is H′(opposite) S′(control) − H′(control) S′(opposite).

| Contact | H′ opposite | H′ control | S′ opposite | S′ control | Determinant |
|---|---:|---:|---:|---:|---:|
| 4182–4188 | −.097478 | .029505 | −.012818 | .021388 | −.001707 |
| 4653–4645 | .099340 | .005304 | −.037451 | .149438 | .015044 |

Even allowing a distinct scalar calibration per junction fails. Set
α = −H′(control)/H′(opposite) using the odd rates. Choose recording probabilities
½+(1+α)t and ½+(1−α)t. The mean price is affine and constant on this
path at the exact calibration. The entropy slope is .017508 for
α ≈ .302682 at the first junction and .151437 for α ≈ −.053393
at the second. Both paths admit t from −¼ to +¼.

With absolute error at most 10⁻⁷ on each listed w and d and .0001 on
each active odd rate, the interval test gives determinants below −.0015
and above .014 respectively. For every compatible exact calibration
|α| < .32 and the corresponding entropy slopes exceed .015 and .149.
A rounded or noisy implemented α leaves work slope H′(opposite) times its
setting error. The bounds condition on the stated preparation, support
and analyser. They specify required precision with no sample-size claim.

This excludes the local entropy assignment as a scalar measure of
this switch work. The [finite gravity implication](../GRAVITY.md#what-would-suffice-for-gravity)
requires a proper region, physical stress including supports and a
fixed-volume area comparison. The cut convention and active price here
do not establish those identifications.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$p.local_entropy"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_local_entropy"
~~~
