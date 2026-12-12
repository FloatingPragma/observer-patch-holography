# What does a second colour pay?

This is a follow-up to the [spatial measurement](README.md). Its signed
endpoint means and the phase dependence were known when this comparison
was designed. The question is whether an actual unit probe can read the
same changes as the ten seam meters. The test uses the second colour at
1557806171, called B in the [uniform experiment](../mobile_response/README.md).
Every test uses a fresh copy after the final writer lottery. No response
is selected on the outcome of the lottery or on where the mobile lower
ends up.

Read the lower's **address** on the rim. To test bond i from holder i to
holder i+1 (indices modulo ten), clear either endpoint if necessary. A
lower at i moves to i−1, a lower at i+1 moves to i+2. There is just one
lower. Send B by its enrolled access path to zero, then along the rim to
i. Retrace the intervening exchanges to restore the intermediate holders.
The target bond is absent from this whole route, including at the wrap.
This leaves B at i and a vacancy at i+1. Compare the summed electric work
just before and just after exchanging those two holders. Reverse all
operations. Count the price of that one exchange, keeping the setup and
restoration separate.

Check all ten addresses and ten bonds with the writer absent, on each of
the seven partial routes, and after the complete tour. Require exact
restoration of the terminal stock and flux, including the access links.
Use the measured prices to infer the change in B's mean price on the
recorded copies. A parked target checks its normalization. These are
additional terminal comparisons and a finite implication from the existing
histories. No second time evolution or new fit is intended.

## From the terminal records to the work comparison

The [exchange rule](../../../electric.py) adds the change of charge at
the departure site to the outward reading. B entering a vacancy from
the left changes Eᵢ to Eᵢ−1. Every other seam is unchanged on this step.
For Eᵢ in electric thirds the electric price in the common work unit is

    Wᵢ = ((Eᵢ−1)² − Eᵢ²)/18 = (1−2Eᵢ)/18.

The [check](probe.py) calculates the difference in total electric costs
on 900 routed copies, including the complete reversal of stocks and flux.
The address measurement commutes with the terminal Eᵢ. Its outcome
controls the preliminary route but cannot change the unconditional mean
of Eᵢ, which that route preserves term by term. A complete winding adds
three thirds and a stored colour turn subtracts one. As each exchange
depends on the two stocks alone for its increment, an added offset
passes through the whole procedure unchanged. This extends the price
check to all 17,550 entries for −32 ≤ n ≤ 32, three stored biases,
nine terminal branches and ten choices of bond. The route restores
the sharp stocks and flux. No restoration of a coherent preparation
after a terminal address measurement is claimed.

Let the terminal probability of the direct writer be ε. The gain is
9 times the driven minus blank mean price of B divided by ε. A parked
target gives one on the illuminated prefix and zero elsewhere. For a
moving target this gain equals the signed electric contrast, including
every off-diagonal entry. The [receipt](probe.json) gives 18 times the
exact bond prices and, for the held six-link route, both mean prices
times 18 × 10¹² and the gain times 10¹². Those means are predictions
from the rounded [signed readings](records.json) using the proved
identity. Rounding to the nearest 10⁻¹² on each mean electric reading
contributes at most 4 × 10⁻⁹ to a single gain.

For example, at cut 32, spacing 1/8, zero stored bias and ε = 1/4000,
the six-link route gives **0.573827332** on bond 0 and **−0.195711020**
on bond 9. The last bond lies outside the direct prefix and the parked
control reads zero there. Reading only the response of B on the
illuminated links would miss this induced change. The comparison checks
the electric part of the booked probe's work. The selected target,
other parked terms, circuit and action calibration remain supplied.

Run from the research repository with the same environment as the
[acquisition](README.md).

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_23.spatial_screening.probe
~~~
