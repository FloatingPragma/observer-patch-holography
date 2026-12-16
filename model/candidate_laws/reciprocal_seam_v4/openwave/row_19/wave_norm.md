# Does the shared mark weigh a conserved pulse?

**Yes on the three matched preparations.** The launch teams measure
a conserved energy of the difference wave. G and X measure a current
into the receiving face. Both predict the entropy slope of the shared
mark at the specified reference. Other circulations break the inference
from total energy to a local response.

[Exact records](wave_norm.json) · [Replay](wave_norm.py) ·
[Independent field and current checks](test_wave_norm.py)

## 2a · Two independent readings

Use the [matched launches](../row_26/face_derivative.md) M=−1,0,1
on Level 202 r3000, shot 0, seed 2026120202, release
`20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups. At each matched local field count
subtract the M=0 readings **before squaring**. The outward and
returning unmonitored GA, CD, EH transfers are the same sharp jumps
on all copies, so they cancel. The difference (E,b) propagates freely.
It can also be prepared alone as the same integer circulation with
vacancies everywhere and zero initial magnetic flux. The test runs this
second implementation through the three writes independently.

The replay extends [the 493 signed rows](../row_26/rail_flux.json)
with five triples in `wave_norm.py`. They retain gateway order from
`strand_chart.json`, `cases.second.rows`, source SHA-256
`63b2253c1f1c95d4955d876589801bb5530983976b4cd441b6259bb0e9f0bbad`,
as [pinned in the rail calibration](../row_27/rail_match.py).
All five enter the local calculation. Replay uses only this extract.

* **Launch.** On the support of the fourteen prepared turns the teams
  count each link once. For either nonzero mark they find 48 electric
  differences of magnitude 1, 32 of magnitude 2 and 12 of magnitude 3
  in thirds. The energy is N=χ(48+4·32+9·12)M²=284χ M².
  The field uses its [registered normalization](../row_26/rail_work.md)
  χ=1/108. The coefficient 284 comes from the source, without fitting a
  receiver. Errors below ¼ per raw electric reading permit exact rounding
  on this integer support.
* **Receiver.** The team of the KB face A–G–X–Y–K–B sees only one
  nonzero boundary electric difference through write three, along
  G→X (1597177767→1597177765). The four readings are
  M times (0,0,−1/81,−8/243). Its last integrated magnetic difference
  is M/243. With error below 1/972 per raw magnetic reading the last
  difference separates all three. Use common gains and a matched zero.

For each face f, put z=b/(3A) and read E along its boundary orientation.
In units of χ the [local balance](../row_26/face_balance.md) is

    u_f = ½ Σ E² + 9A z² − z Σ E,
    u′_f − u_f = Σ (E + E′)[(E′−E)/2 − z′].

The second line uses E′−E=z′−z′_twin on each dart. Incoming currents
cancel across twins, and completing squares makes u positive for
degree ≤6A. Thus N=χΣu is conserved on the closed chart. On a cut,
retain the currents. The numerical check completes the causal stencil
for the receiving links, without treating a cropped chart as closed.
Only GX contributes to the KB inflow. Successive currents divided by χ
are M² times (0,1/13122,187/354294). Their sum equals the held local
storage 107 M²/177147. At write two this gives a prediction from one
electric difference before either final magnetic reading.

## Which entropy and which excess?

For the difference M of two independent fair strict collar bits the
reference probabilities are (¼,½,¼). For any normalized variation of
this three-outcome lottery,

    δH(M) = log(2) δ⟨M²⟩ = log(2)/(284χ) δ⟨N⟩.

Biasing independent bits alone gives zero slope at fairness.
A supplied lottery increasing both unlike-bit probabilities by t/2
and decreasing both equal-bit probabilities by t/2 keeps both bit
marginals fair and gives slope log(2) per t. Keep the mark outcomes
distinct from the four ordered bit pairs. Subtracting the two **total**
field energies instead gives χ(284 M²+242 M). The extra cross term
would report a change for a pure shift between the two outer arms,
even at zero entropy slope.

## What can hide outside the cut?

Use additional hexagons selected by oriented darts (4084,4087),
(4084,4600), (7684,7816), (7681,7692), adding 1597170000 to the IDs.
For turns (a,b,c,d) their squared norm divided by χ is
6(a²+b²+c²+d²)−2(ab+cd). They have zero cross term with the reference.
All six sharp source visits remain balanced.

* On M=0, turns (−4,1,−4,3) give N/χ=284. The two BK magnetic
  histories and all eighteen oriented histories on fourteen links stay at reference
  through write three. Turns (−8,−2,−5,0) likewise match the **raw**
  excess 526χ of the positive arm with no local response.
* On M=1 one extra turn around the first hexagon leaves those records
  unchanged from M=1 while raising N/χ from 284 to 286.

**2b · Limit for OW-19.** This is a conserved positive field comparison
and a local energy current. Identifying its contribution to gravitating
stress, its proper spatial profile and the excess inferred from motion
and light requires an additional physical implication. Agreement on
one cut does not fix the unseen circulation.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_19.wave_norm`
from the repository root.
