# Distinguish an electric force from a common force on the central marked edge

Observer 0 and neighbour A compare a source switch, a calibrated guide exchange and the arrival of a freely released tag. A positive and a negative test charge respond with opposite signs. Together their readings predict the held neutral release. The result puts a finite bound on any additional common potential step in this instrument. This time the source, free probe and two proposed first-light comparisons belong to the **same central aperture**. [Original report and light records](../../row_27/marked_front/README.md)

## Where and when the records were made

Observer 0 is 1597151118. A is 1597151106. The enrolled bond between them is the guide. The 110-owner material sample is identical on the radius-3,000 and radius-7,904 Level 202 cuts. The four original histories have 379 events. The native origin marks at O0/A1 and O7/A8 and the commissioned front timings refer to these same two owners. The releases below are fresh, reproducible preparations of their guide, with separate local clock readings in the two source arms. They are not passages recorded by the historical journals. [Histories and event assignments](../../row_28/comoving_echo/shared_order/README.md)

Use the Gauss-balanced stock and flux preparation of the marked-front study. A remote exchange moves one red single from 1597150796 to 1597150790. The source seam's oriented flux falls from 1 to 0 in units of one charge-third. Direct summation over the aperture yields an electric work change of −1/2 in the local quadratic meter before field evolution. The source stocks have equal load, and their exchange is then held. This is the energy change of the specified preparation. Its total enclosed active mass, including its actuator and stresses, remains unweighed. No detector force enters the energy calculation.

A red single (charge +1) or lower weak single (charge −3) is moved from an existing reserve to O by a charge-conserving transposition. Its outward and return strokes restore the intermediary labels. The neutral vacancy is a separate preparation. Before the source exchange affects the guide, its differential oriented field is zero. After one ordinary update of all 14 enrolled faces the switched-minus-reference guide field is **−1/9** from A to O, for every tag. Hold further curl updates during the free material dwell and leave only the guide exchange active. All load costs on the aperture are retained. Its neighbour data include the full material neighbourhood of both guide ends and both source ends. These conditions concern a booked apparatus.

## Measure the strength and direction of the guide response

Take A as the inner site and O as the outer site in the proposed radial test. Write \(J>0\) for the guide exchange and \(\delta\) for the inner-minus-outer energy difference. In the two position states, including their electric records, \(H=(\delta Z-JX)/2\) up to a scalar. A standing even-exchange launch has zero initial current. Its initial inward probability-current slope is \(-J\delta/2\). At a common local duration, two independent coherent preparations give \(Y_{+X}=\delta k\) and \(Z_{+Y}=-Jk\), with \(k=\sin(t\sqrt{J^2+\delta^2})/\sqrt{J^2+\delta^2}\). Their measured ratio \(-Y_{+X}/Z_{+Y}\) determines the signed detuning in units of the guide exchange. A separate two-frequency hand at A fixes the magnitude of \(J\) on the verified first phase branch. Counts in the two source arms use independent hand banks. The subsequent sharp release starts localized at O and evolves freely, with no command to move the tag. [Raw readouts and controls](readings.json)

| Probe charge in thirds | Exact source-induced change in \(\delta/J\) | Simulated counting interval |
|---|---:|---:|
| Red single, +1 | −1/9 | [−0.116234, −0.104910] |
| Lower single, −3 | +1/3 | [+0.317627, +0.344297] |
| Held neutral vacancy, 0 | 0 | [−0.003015, +0.002977] |

A charge \(q\) moving inward changes the guide flux from \(F\) to \(F+q\). Its electric energy difference is \(qF+q^2/2\). Comparing the two source arms cancels the tag's electric self-energy, any static site bias and the tag-specific background flux. This gives the exact change \(q\Delta F\). The source-induced current slopes are therefore +1/18, −1/6 and zero, in the calibrated exchange-time convention. They quantify transfer through this guide. Physical bulk acceleration requires a proper length, an inertial calibration for the released body and the corresponding propagation law.

If the measured shifts had a universal potential contribution \(U\) in addition to the independently measured electric field, they would read \(d_+=m_+U+E\) and \(d_-=m_-U-3E\). Thus \(3d_++d_-=(3m_++m_-)U\). The exact cancellation forces \(U=0\) on this measured comparison for **any positive response weights** \(m_+,m_-\). With finite counting uncertainty the weighted common contribution \((3d_++d_-)/4\) lies between **−0.007769 and +0.007392** guide-exchange units, rounded outward. The finite implication only claims this arm, direction, scheduling and decomposition. A different stress, metric or probe coupling can give different readings. [Algebra and uncertainty theorem](ChargeEven.lean)

## Hold out the neutral trial and challenge the detector

Use only the two charged contrasts, the neutral reference calibration, and the switched arm's independent clock bank. At the later clock appointment they predict that **3.89075–3.99733%** of sharply released neutral tags will reach A. The withheld switched-neutral stock count gives **3.93822–3.95686%**, rounded outward. As a sensitivity control, an actual auxiliary exchange between A and owner 1597150785 acts for a quarter unit on an equal-amplitude launch. Its interference signal \(\sin(1/4)/2\) has the same sign for all three tags. The controls resolve 0.1235–0.1240, even with transfers to the auxiliary site retained in the denominator. This qualifies sensitivity to a sign shared by the tags. It does not inject a gravitational potential. The 56 binomial frequencies have simultaneous coverage of at least 99% on the declared simulator ensembles, using \(2^{29}\) independent preparations per binary bank.

**OW-26 stays open.** This source produces a measured electric response and a bounded common force on the very edge used in the metric reconstruction. It supplies no independently calibrated source-to-exterior mass ratio, force at a second areal radius or Newton coupling. Finite source energy can change while the supports or the preparation compensate its gravitational weight. A common change in both clocks can also leave a two-site differential unchanged. The force test would credit a resolved charge-independent attractive contribution, subject to those source, inertia and proper-ranging calibrations. [Static Newton theorem and current grade](../submission_preparation/PR_DRAFT.md#7-december-2026--status-of-the-static-shell-theorem)

## Replay

From the repository root or research packet:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m model.candidate_laws.reciprocal_seam.openwave.row_26.central_release.measure
(cd Lean && lake env lean -j1 ../model/candidate_laws/reciprocal_seam/openwave/row_26/central_release/ChargeEven.lean)
```

Add `--archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"` to reacquire the bounded material sample from both original releases.
