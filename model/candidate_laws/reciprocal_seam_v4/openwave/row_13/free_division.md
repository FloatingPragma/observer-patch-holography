# Does a division last after the separator leaves?

**On this ten-holder guide no preparation can remain certainly split across the vacancy through five visits starting at A. Four visits can pass perfectly.** Even allowing two determinant triples to touch, no preparation remains certainly divided through sixteen visits. Both results cover N and P, including outputs prepared with arbitrary work before release.

[Calculation](free_division.py) · [Receipt](free_division.json) · [Checks](test_free_division.py) · [Four-visit price](finite_threshold.md)

## 2a · One final reading on each free trial

Use the [mobile comparison](../row_14/mobile_charge.md) with holders 1557806147 through 1557806862 and companion 1557806145 parked. The simulated follow-up uses Level 202 radius 7,904 wiring of release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep exterior, parked faces, electric writes and every scheduled exchange. Allow any input in the signed 12,600 directions of the chosen inventory. Remove the separator. Start counting at the next A appointment, including waits in the holders' continuing records. Each trial ends at a uniformly chosen stop from zero through the stated number of visits inclusive, with no earlier measurement.

| Shared terminal question | Visits | Chance of no, per trial |
|---|---:|---:|
| Interior vacancy with 0, 3 or 6 positives on its left? | 5 | > 1/400 |
| In the [four-visit division class](finite_threshold.md#which-divisions-are-tested)? | 16 | > 1/15,000 |

The first answer requires only vacancy and positive locations. A no excludes every [singlet division across that gap](singlet_cuts.md), without a colour measurement. The second includes all singlet gap divisions and also a product of two alternating triples at **any** vacancy location. Use the same supplied binary singlet detector as in the price test. A touching colourless tail alone need not qualify. The two questions overlap. Neither contains the other.

These are conservative lower bounds on probabilities for identical releases, not sample frequencies from the primary archive. They hold in every later A window of the uninterrupted release. A six-stop window can always be reached with up to three preliminary waits or visits. The conclusions allow the division to return between failures.

## Why five?

Number positions 0 through 9. A, B, C, D visit bonds with left indices (6,2), (7,1,5), (4,8,0), (3). Each visit changes the number of positives left of the vacancy by at most one. Within a sequence of certain yes answers to the first question, each of 0, 3 and 6 therefore propagates separately. Their possible vacancy positions are respectively 1–3, 3–6 and 6–8. At each encounter of a vacancy with an occupied site both transfer and stay have nonzero magnitude. In the [native gate](steady_pair.py), the turn frequency is between π/4 and √((π/4)²+(1/6)²) from the cut squares, so both sine and cosine are positive.

The following argument checks certainty without a numerical tolerance. Call an occupied upper or lower a weak label. A forbidden crossing cannot cancel against a stay if the reverse order was already excluded at entry. The crossing then takes each allowed order to a distinct forbidden one with a nonzero coefficient. Other disjoint turns act unitarily on the remaining labels. This reasoning also works backwards through a visit, since its inverse has the same nonzero stay and transfer magnitudes. In particular, certainty at **both** ends of a visit excludes a vacancy facing a positive on an active bond at either stop. Their exchange would change the count on the left by one. The argument permits interference whenever both incoming orders are possible.

**Three positives on the left.** A certain yes before and after A precludes a vacancy at 3 or 6 at either stop. An outward exchange would leave the block, and no input on the other side can cancel it. The same positions must be absent just before the second A. Only B can move the vacancy to 6 between these two tests. Thus it must also be absent at 5 after the first A. This leaves only 4 after the first A. At C a nonzero part stays at 4 and at D part of that moves to 3, a contradiction.

**No positives on the left.** After A a vacancy at 2 requires a weak label at 3. After B the vacancy must be at 2 alone. A vacancy at 1 would reach the endpoint at C, and one at 3 would survive C and reach 4 at D. Now reverse B. Its stay part at 2 is nonzero and preserves the label at 3. Any positive at 3 would therefore contradict the condition just after A. The three weak labels after B must occupy 0, 1 and 3. C preserves these locations. D transfers a positive from 4 to 3 with nonzero weight, so the next A cannot pass with certainty.

**Six positives on the left.** After A a vacancy at 7 requires a weak label at 6. A vacancy at 6 would cross a positive at B, and one at 8 after B would reach the endpoint at C. Thus after B only 7 remains. C and D preserve the labels at 6 and 7. To pass the next A, site 6 must already be weak after B. The three weak labels then occupy 6, 8 and 9. Reverse B again. The vacancy can stay at 7 while the positive at 5 transfers to 6. This component has nonzero weight because the reverse input has only that one arrangement of weak locations. It contradicts the condition just after A.

A sharp control also works with the stricter colour question. Supply the inverse of A applied to a split with layout CCCU0LLCCC on N or CCCU0ULCCC on P and the two determinant triples. C here denotes a positive. Applying A restores that layout. B mixes only within the weak pair or within triples. At C and D the vacancy still meets only weak labels. All five stops through D therefore pass. At the next A the gap test fails with probability about .12505 on N and .12504 on P. The inverse is a preparation choice. The receipt gives failure probabilities in billionths. Pausing exchanges throughout, leaving electric phases active, preserves either certain division indefinitely.

## Quantitative bound and disturbance

Let V embed the allowed directions and Uⱼ denote the unmodified next visit. For the first question use the three blocks above with 540, 1,800 and 540 columns. The second uses all 3,384 columns together. Multiply the compressed visits V†UⱼV in time order to obtain M. Its squared norm bounds the probability of passing **every** ideal binary projection from release onward, keeping no information within a yes. The [dyadic residual test](finite_threshold.md#certificate-and-controls) on 12(I−M†M) uses shifts 47/64 and 4/64 respectively, residual below .005 and assumed assembly error at most .0001 in operator norm of that scaled matrix. Thus the lost probabilities exceed .06 and .0047. For successive disjoint aligned blocks the corresponding survival bounds multiply, even after selection on previous successes.

To remove the monitors, pull all the yes projections Pⱼ back to release by the free gates. Starting with unit x, define y initially x, replace y by Pⱼy at each stop and denote the discarded vectors by dⱼ. Their squared lengths sum to the monitored loss L. The free miss probabilities are qⱼ = ‖(I−Pⱼ)x‖². Hence

    L/2 ≤ 1−√(1−L) ≤ Re ⟨x,x−y_final⟩
        = Σ Re ⟨(I−Pⱼ)x,dⱼ⟩ ≤ √(L Σ qⱼ).

Divide by the number of stops to obtain the terminal bounds. Purification covers mixtures and entanglement with a disconnected separator. This argument needs no claim about simultaneous unrecorded trajectories.

## What this decides for binding

This finite guide cannot demonstrate permanent breakup by a certain gap or by the wider four-visit division record, even after a large input of work. The same obstruction affects prepared fragments, so its presence alone cannot distinguish binding from confinement by the apparatus. The price of *creating* a split, the cost of *maintaining* it with contacts changed, and mechanical escape on a longer or open path are different measurements. No conservation of the four-visit price, mass standard or shared spacetime scale follows.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_free_division"
~~~
