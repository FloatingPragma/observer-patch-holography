# Can late reports tell observers who sent them?

[Plan and correction](LATE_PLAN.md) · [Reader](late.py) · [Trial](late_trial.py) · [Tests](test_late.py) · [Earlier calibration](LINK.md)

**Yes, in the tested class.** Given 22 consecutive local deliveries at every home, observers recover all **5,100** directed contacts and their relative offsets across four settled Hinge Pairs screens. They predict all **40,800** later lane totals. Hinge Corners also passes, with a different response. The final law remains open.

**2a and 2b · OPH-09 to OPH-11.** Each home reports three streams in its own order. A value is the sum of three external words on one side at one arrival. The comparison receives no identifiers of opposite homes or lanes, corner labels, orientation, opening, time at settlement, gain, local rate or embedding. It assumes that the same home groups the same three streams at each delivery, with consecutive deliveries, exact integers and common units. The dynamic hypothesis is a specific family of linear returns. The test asks whether records distinguish the ways to connect and align those returns.

## 2a · A comparison that does not require the launch

For one home let $x_t$ be one of its three inputs and $u_t$ the sum of all three. Test each lane at each other home as the possible reply, using the candidate's position $t+l$ as $z_t$. Try every integer $l$ from $-3$ to $5$. A negative index difference can arise when the receiving history starts later. Each list has its own origin.

Here is why the contact imposes a testable relation at any age. Work in raw units. Write $G$ for gain, $a=\pm G$ for its value with the send sign, $m_t$ for the sum of the three internal means, $d=1/h$ for the number of inputs per corner, and $D_t=d m_t-u_t$ for the internal total. These quantities derive the test. The reader receives only the data above.

* Reflection and delivery give $z_t=a(2m_t-x_t)$ when the match is right.
* On the [local two-step rule](README.md), summing the internal slots cancels the opposite turns at the intermediate delivery. Thus $D_{t+2}+G^2D_t=2G^2(d-3)m_t$.
* Substitute for $D$ to obtain $m_{t+2}=h(u_{t+2}+G^2u_t)+(1-6h)G^2m_t$. Eliminate both means to get

$$
z_{t+2}=-a x_{t+2}+2ah u_{t+2}
+(1-6h)a^3 x_t+2a^3h u_t+(1-6h)a^2z_t.
$$

Use positions $t=3,\ldots,14$ counting from zero. Fit the five coefficients freely. A match needs a consistent system of rank five with exactly the displayed relationships, a nonzero signed integer gain and a positive rational response. A consistent system of lower rank leaves the test unresolved. All 12 equations must hold.

**Exact elimination.** For speed, take two integer combinations of the first six comparisons that annihilate the four input columns. A valid reply gives two proportional columns after this projection. A nonzero determinant modulo 1,000,003 proves the integer determinant is nonzero. Sums of six products of reduced residues and the final difference of two products fit signed 64-bit arithmetic. Check every survivor by rational elimination on all twelve comparisons. The test without the filter checks all 30,780 possibilities at Level 0 on Hinge Pairs.

The first Level 0 fits rejected every contact on both laws. The code put the coefficient of $x_t$ in the position of the coefficient of $z_t$. The [original failure](LATE_PLAN.md) gives the measured values. The corrected test checks the first match explicitly and reserves a new Level 3 opening on both laws.

## 2b · Can the histories be aligned consistently?

Require one choice per lane. Require reciprocal partners with opposite signed gains and lags summing to two, one common absolute gain and one rate per home. If $o_i$ is the start of home $i$ relative to the earliest of these lists, then a one-delivery transfer gives $o_j-o_i=1-l_{ij}$. Integrate the measured differences from one home and check every loop. Connectedness fixes the relative starts up to one additive constant.

In this comparison a round trip takes two deliveries. If each leg takes a positive integer number of deliveries, both legs take one. Without that constraint a change of origin can trade against an asymmetric delay. For example, adding $b_i$ to each origin and $b_j-b_i$ to the delay from $i$ to $j$ leaves the measured lag unchanged. The lag sum alone cannot separate travel and processing. The comparison establishes neither independent proper duration nor a global physical clock.

The [trial](late_trial.py) orders each home's lanes and the list of homes by separate shuffles. It withholds eight initial groups plus a shift of zero to two per home, with the same choices on the control. Every reader receives 22 groups. Once the network is recovered, start with the last three groups common to all histories. Predict **all** subsequent inputs recursively, without inserting any later report. Score eight groups beyond the end of the latest list. Only then compare partners, orientations, offsets, gains and responses with the reserved labels and first reports.

| Level | Root | Opening | Directed contacts | Wrong if all starts coincide | Held totals per law | Misses on Pairs with control response |
|---|---|---|---:|---:|---:|---:|
| 0 | 0 | 14130278 | 60 | 38 | 480 | 480 |
| 1 | 12 | 14130279 | 240 | 144 | 1,920 | 1,920 |
| 2 | 7 | 14130280 | 960 | 626 | 7,680 | 7,659 |
| 3 | 5 | 14130281 | 3,840 | 2,538 | 30,720 | 30,652 |

Reverse tree priority on odd levels. Both kernels run the repair and check every delivery against an independent implementation. Of 141,417,900 possible directed matches and lags per law, exactly one per lane survives. Every measured offset agrees with the withheld start differences. Forcing equal starts excludes the unique match on 3,346 lanes. Keeping the inferred gain, network and starts while forcing $h=1/5$ misses 40,711 future sums on Hinge Pairs and none on Hinge Corners.

[Hinge Pairs receipts](late.json) · [Hinge Corners receipts](../hinge_corners/late.json). Each digest covers one complete 40-delivery kernel trace. These counts describe the exact trials. A different preparation can produce ties. A silent record gives zero rank. Dropped samples, different local units and finite resolution require separate tests. In particular these integers can grow with age. The test leaves open how much information an observer must retain.

```sh
python -B -m model.candidate_laws.hinge_pairs.late_trial
python -B -m model.candidate_laws.hinge_pairs.late_trial --control
```
