# What can a remote field reader recover from the joined release?

**One signed reading at P recovers everything that the unprobed exterior field can tell these observers about the terminal charges at a chosen stop.** It distinguishes a lower at H alone, one at I alone, and the combined case of both or neither. A separately launched pilot has the same timing and transfer on all 28 placements.

[Exact taps and groups](joined_light.json) · [Calculation](joined_light.py) · [Controls](test_joined_light.py) · [Material preparations and probabilities](../row_26/joined_probes.md)

## 2a · Two successive experiments

Use the [registered fork](fork_light.md) and [additional ports](aperture_clock.md), release `20261203-electric-seams-v1`, Level 202 radius 3000, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The archive supplies the local contacts. The preparation, stopping, handoff, clock alignment, field initialization and detectors are simulated follow-ups.

Start with lowers at D and C, colours elsewhere on HGIDCFBA. In order CB, CD, GI, DG, GH, BF, BA the electric readings are (−3,0,−1,−3,−1,−1,−1) in thirds. At a chosen material count including waits, stop the release and hold the charges. Use the [stopped handoff](aperture_delay.md) on each terminal charge layout with its Born probability. Keep every trial. Retain its electric writes, the fixed exterior and zero initial magnetic difference. Subtract the frozen initial layout with the same apparatus. Use a fresh copy for each material stop. The observers start new local field counts at handoff, one declared field step per continuing write. No simultaneous evolution of mobile matter and the transverse field is used.

Let T = 1{lower at H} − 1{lower at I}. Write C for oriented seam by face incidence. In the [field chart](../../../reciprocal_seam/SPEC.md#declared-construction), G3 toward H has row sᵀ, the merged face minus the central hexagon. G1 toward I has the opposite row. The other five links have zero incidence. GH and GI each increase by four when the corresponding leaf holds a lower. Hence for the entire terminal electric change e,

    Cᵀ e = 4T s.

The calculation checks all 28 lower placements by the tree exchange support. Six give T=1, six give −1, sixteen give zero. Each count refers to distinct placements. Their probabilities depend on the preparation. For raw face flux p and accumulated potential q, start p=q=0 and repeat with registered face weights A,

    p ← p − (4T s + CᵀC q)/3,      q ← q + A⁻¹p/3.

The electric change is e+Cq. **Every seam outside the tree has e=0.** Induction proves that all such readings and all magnetic changes at every available write depend only on T, even beyond the numerical windows below. This holds on a common full chart, with no source label, clock drift or additional branch-dependent field input. It need not hold on the tree. HI and DC both give T=0, while their direct GH readings differ by four. A different stop gives a new distribution of T.

## The receiver and an independent pilot

P 1549354416 reads ports 0,2,8 and R 1549365868 reads 10. Separately, at handoff G 1549354373 adds ±s to p on matched trials, with identical material preparation. Take the half difference of the readings. At G3 also subtract mirror-off from mirror-on, where the chosen receiver of incidence r adds γr(rᵀq) to p after every field step. This supplied mirror can do work. All earlier taps vanish in the indicated channels.

| Port | Local field write | Passive change | Unit pilot | G echo write | Echo at γ=1 |
|---|---:|---:|---:|---:|---:|
| P0 | 1 | −4T/9 | 1/3 | 2 | 1/9 |
| P2 | 1 | 4T/9 | −1/3 | 2 | 1/9 |
| P8 | 2 | T/162 | −1/216 | 4 | 1/46656 |
| R10 | 3 | 5T/17496 | −5/23328 | 6 | 25/544195584 |

On each layout the pilot difference cancels the electric drive, including under mirror feedback. With the same update at every write, the passive change is −4T/3 times the cumulative pilot response, since the drive repeats before every step. By reciprocity the leading echo equals γ times the squared pilot tap. The G3 incidence equals H8 plus H2, so the [two-aperture returns](aperture_clock.md) also predict the P8 and R10 entries. All shortest legs use the closed faces in those records. The numerical replay uses no later truncated-chart values.

**Single-port inversion.** For a resolved passive P0 change Y at one, the two moments are

    m = E[T] = −9 E[Y]/4,    v = E[T²] = 81 E[Y²]/16.
    Pr(T=±1) = (v±m)/2,       Pr(T=0) = 1−v.

This second moment requires resolved amplitudes or a calibrated noise subtraction. The mean alone misses an even mixture of opposite signs against zero. With known blank and gain, absolute error below 2/9 per amplitude allows nearest-level sorting. A stable positive gain can be divided out with the first P0 pilot tap. These are detector requirements, with no claim about archived resolution.

**Held control.** Replace only the pilot by H8. Both first P responses agree, but P8 at two gives +1/54 instead of −1/216. The sign distinguishes them even with unknown fixed positive gain. Absolute error below 2×10⁻⁸ in the unit-gain difference separates the predicted weak G echo from R from zero. Missing this echo would not by itself establish a longer flight.

## 2b · Can a later pilot reveal a changed flight time?

Keep a common alignment of local marks, a fixed launch schedule and the same linear apparatus on every layout. A predetermined sequence of linear mirrors with memory can change the pilot response equally on all layouts. Include the memory in the field variables x. For each held layout b and arbitrary signed pilot sequence u, the update has the form

    x(n+1) = Lₙ x(n) + fₙ(b) + Bₙ u(n),    y(n) = Cₙ x(n) + dₙ(b).

Subtract trials with opposite u and divide by two. Starting from equal histories before the pilot, the difference follows the same recursion with f and d zero. Induction removes b at **every write**, even when the pilot follows a long passive interval. This also holds separately with each mirror programme on or off. Thus the calibrated impulse, its first nonzero arrival, ratios of nonzero taps and phases where defined are all source independent. This proof assumes common launch and detector gains and delays, or their independent correction. Pooled agreement alone cannot establish common transfer on each layout.

**A source-sensitive deadline with unchanged flight.** At [material mark 8](one_sign.md) send +s at handoff. The first P0 reading is \(1/3-4T/9\). It exceeds \(1/2\) exactly when T=−1, robust to absolute errors below \(1/6\). The deadline therefore has precisely the source-dependent success probability p in that experiment. Yet the signed pilot tap stays \(1/3\). On independent copies with matched layout distributions the half difference has this mean and variance \(8\,\mathrm{Var}(T)/81\) before detector noise. Taking a threshold before subtraction or triggering a later send from a reported hit can change recorded waiting times. Such a trigger requires a causal report to the sender and a new launch mark. Compare delays from the actual send.

As with the [two-visit sector clock](singlet_clock.md), a changing waiting statistic alone supplies no proper-time calibration. A differing calibrated pilot contrast would challenge at least one of the fixed transfer, calibration or scheduling assumptions. Interpreting it as gravitational delay or deflection would still require independent clocks and bearings on that same domain.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m "$m.joined_light"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_joined_light"
~~~
