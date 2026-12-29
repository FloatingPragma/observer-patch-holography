# Time a release before and after its return from the weighed contact

The [reply to J](caller_clock/README.md) brackets the arrivals in the same direct and reflected preparations and tests which conversions between the two receipt clocks can hold.

Can a local receiver tell whether a prior return from X slowed a probe? On matched copies of the settled optical preparation, J sends a probe down the same guide in two ways. In the first J issues directly. In the second J pays the optically weighed X, X pays J back, and J's next door starts the guide. One extra grant at J starts a reference beside the science release. Observer 32670726 reads which inlet delivered its first receipt. The clock for that comparison is its own ordered book. [Optical weighing of X](../../../../energy/rest_pair/optical_x/README.md) · [Previously verified J→X→J return](../README.md)

| Reference guide | Direct probe, first receipt | Previously reflected probe, first receipt | Swap receiver inlet priority |
| --- | --- | --- | --- |
| 10 contacts | Reference | Reference | Same order |
| 12 contacts | Higher-priority inlet | Higher-priority inlet | Order reverses |
| 14 contacts | Science | Science | Same order |

**Observer measurements (2a) and shared event order (2b).** The fixed science path has 12 contacts. All three clock guides enter through the same final neighbour. Choosing the shorter or longer reference correctly predicts the held order after X from the direct-probe comparison. The two issues at J occur at one native service visit. Across the two preparations the whole comparison uses the same downstream roster and the same two receiver inlets. Native visit numbers audit the payments. The order above can be read from the receiver's receipts alone, given its inlet chart.

Withhold the reference grant and either probe still reaches the science inlet. Divert the optical deposit away from X and the attempted J→X→J return stops at X. With this missed return, the extra clock grant alone can pay the **science** inlet through J's next door. A science receipt in isolation therefore cannot identify which input paid it. Both receiver receipts, the local histories at J and X, and the funding record distinguish the enrolled preparations. With the prepared optical catch but no probe or clock grant, the receiver records zero receipts. Each optical prefix is checked word for word against the original, in both circulation senses, on bounded Level 202 collars 8 and 9. [Plan](PLAN.md) · [Guides](routes.py) · [36 archived comparisons](books.json.gz) · [Independent reader](read.py)

### Infer two masses from one kind of scattering

Assume a projectile of rest energy μ scatters elastically backward from a freely recoiling target initially at rest with rest energy M. Use one local inertial frame and set c = 1. Let E be the incident total energy, fE the reflected total energy with 0 < f < 1, and R the reflected transit time divided by the direct transit time for the **same free flight distance**, corrected for emission and detection delays. Both f and R must be measured independently of the mass fit.

Write p and q for the positive incident and reflected momentum magnitudes. The speed law gives q/p = f/R. The common projectile mass shell gives

$$\frac{\mu^2}{E^2}=\frac{f^2(R^2-1)}{R^2-f^2}.$$

The target carries momentum p+q and energy M+E−fE after the encounter. Its unchanged mass shell therefore gives 2M(E−fE) = (p+q)²−(E−fE)². Since (p−q)(p+q) = (E−fE)(E+fE), this fixes

$$\frac{M}{E}=\frac{fp+q}{p-q}=\frac{f(R+1)}{R-f}.$$

Thus a calibrated energy fraction and speed ratio can determine both masses in incident-energy units. At fixed f, the squared projectile mass increases with R and the target mass decreases with R. A calibrated match R = 1 at any f < 1 forces μ = 0 on this elastic domain. Finite precision gives an interval. [Single-return ambiguities and two-energy alternative](../MASSES.md) · [Finite mass-shell implication](ReturnSpeed.lean) · [Exact rational checks](read.py)

If a separate measurement gives f = 1/3 and calibrated reference times bound both transit times between 10 and 14 common units, then 1 ≤ R ≤ 7/5. This gives μ²/E² ≤ 3/52 and 3/4 ≤ M/E ≤ 1. The two previously indistinguishable elastic accounts with μ = 0 and μ = E/4 predict R = 1 and √(15/7), respectively. The latter would miss the bracket. If each endpoint has combined clock, guide, launch and detector uncertainty δ in these units, the exclusion holds only while (14+δ)/(10−δ) < √(15/7), or δ < 0.259 units (rounded). An absolute mass additionally needs the energy unit E.

**Present scope.** The data establish a common optical-return race with a working early/late control. Ten and fourteen count paid contacts. Converting their reference travel times into the numerical bracket above requires a calibrated clock and guide delay, including turns, contact response and the mixer J. The optical deposit, probe return and payment at the mixer have been followed through actual tickets. Identifying the post-mixer signal with the same free carrier, establishing an elastic free target, and measuring f on it remain open. The matched order also admits ordinary routed payments at a common guide cadence. These data provide an instrument for OW-02 and OW-30. A physical rest energy still requires those calibrations.

Run `python3 -IBS read.py` for the independent replay and exact inverse checks. Run the candidate's Python environment with `python -B acquire.py` to reproduce both native collars.
