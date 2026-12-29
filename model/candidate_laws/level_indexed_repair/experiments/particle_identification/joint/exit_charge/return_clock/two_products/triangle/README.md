# Three pairs of emissions from one source

**33363969 paid each of its three possible outlet pairs on the same complete Level 202 apparatus.** Only its initially ready door changed. In every release the source received two grants in advance, spent both at local receipt credit zero, and returned to its original holding of one. Each recipient independently confirms a ticket on its first local receipt. [Bilateral books and paid panels](books.json.gz)

| Source's two outgoing slots | Payees in the recorded order | Signed changes at payees | Signed remnant at source |
|---|---|---|---|
| 0, 1 | 33360896, 33363974 | −⅓, +1 | 0 |
| 1, 2 | 33363974, 33358336 | +1, +⅓ | −⅔ |
| 2, 0 | 33358336, 33360896 | +⅓, −⅓ | +⅔ |

Every payee gains one holding. The two interior payees can each perform a task immediately after receiving. The exterior catcher 33363974 starts vacant; its receipt reduces the price of its next task from two grants to one. In the first row the source's entire initial +⅔ reaches the two recipients under the established task meter, although its ready door still changes. With one grant the second ticket is absent; with no grant the source stays quiet. The last row exactly reproduces the [previous opposite-sign experiment](../README.md). [Signed task calibration](../../METER.md)

**Which settings could represent momentum-closed two-body emission?** Suppose an independently identified parent is initially at rest in one common inertial frame, each of these three physical ports represents one fixed outgoing unit direction $e_i$ in that frame across settings, and each product has positive momentum magnitude. The magnitudes may vary with both port and preparation. Some pair must have $e_i\cdot e_j\ge-1/2$, since $\|e_0+e_1+e_2\|^2\ge0$. For that pair and any two such magnitudes $p,q$,

$$\|p e_i+q e_j\|^2 \ge p^2+q^2-pq \ge (p+q)^2/4.$$

In at least one of the three measured settings, the emitter, guide or other channels must therefore absorb net momentum of **at least half the two outgoing scalar momenta summed** if total momentum is conserved. Three coplanar directions separated by 120° with equal magnitudes attain the bound. This applies the [three-bearing argument](../../../../prong_bearings/catchers/incidence/BEARINGS.md) to the full momentum in a parent rest frame. No measured door price enters the formula.

If separate momentum measurements closed both control pairs (0,1) and (1,2), directions 0 and 2 would both oppose direction 1. In the original pair (2,0) both momenta would thus point **in the same direction**, requiring compensation of their full scalar sum. More generally if each control's residual fraction is at most $\epsilon$, the angle of $e_0$ and of $e_2$ from $-e_1$ is at most $2\arcsin\epsilon$. This follows because the smallest ratio $\|p e_i+q e_j\|/(p+q)$ at fixed angle $\theta$ is $\cos(\theta/2)$, attained at equal magnitudes. The original pair's residual fraction must be at least $\max(0,1-2\epsilon^2)$, or 98% if each control closed to 10%.

The native records establish all three outlet pairs and work readings. They supply no inertial bearings, momentum magnitudes or independent balance for the guide. Any one pair by itself, including the original opposite-sign pair, can still have equal and opposite momenta consistent with these records. A zero signed task remnant in the first row does not establish zero recoil. [Stopping-work mass criterion](../../inertia/RECOIL.md)

Run `python3 -IBS read.py` for the archive-only replay and `python3 -IB acquire.py` for native reacquisition. All 18 exposures share both receiving priorities and reproduce on physical collars three and six. [Scorer](read.py) · [Acquisition](acquire.py)

Three separately funded probes read branch coverage and the complementary single reverses the measured source menu. [Experiment and controls](guide_response/README.md)
