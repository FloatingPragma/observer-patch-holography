# Exchange score and field work

**Scope**: static comparison on the complete 80-observer Level 1 sphere with two chosen launches, one calibrated field work reference and a separate charge-disclosure intervention.

Write $C$ for face incidence and $A$ for the diagonal areas. The [field work](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_13/unconditional_breakup/PROOF.md) on a displaced copy satisfies

$$
18W=\|E-CB/6\|^2+B^\top(A-C^\top C/36)B .
$$

An exchange shifts component $e$ of $E$ by the signed charge difference $d$. Subtraction gives $18\Delta W=d^2+2d(E-CB/6)_e$. Equal-charge moves cost zero. The incoming residual radius $r$ contributes at most $r|d|/9$ uncertainty to the initial increment at any wait. For simultaneous disjoint moves the increments add. The controller tracks the identities of the nine via bookings, including zero-charge stocks that a charge reading alone cannot distinguish from vacancies.

At the two negative sites the raw sum −3 on up to three links costs at least three squared units per site by Cauchy–Schwarz. If they share a link their union needs sum −6 on at most four links, costing at least nine. Thus the work is at least 6/18. The formal inequalities [`disjoint_negative_owners`, `adjacent_negative_owners` and `two_stars`](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_13/released_field/ElectricStars.lean#L31-L51) use a common denominator for the charges. Two disjoint stars attain it in the [disconnected and connected examples](data/breakup.json). Reaching that minimum from a particular launch raises a separate question about the peak work along the path.

The [score proof](PR.md#why-the-price-follows) uses the transverse residual difference after a compensated exchange. For a swap of sites $i,j$, multiply the unit squared norm from the [detector](data/contrast.json) by $(q_i-q_j)^2$. The [short check](headline.py) constructs the 81 assignments in `assignments`, sums eligible losses divided by $18\cdot81$ in `gap` and evaluates the lower bound using the pinned census minima and launch work. The root enclosures round down the first term and up the second at scale $10^{12}$. The [three scalar Lean implications](Score.lean) require the [listed hypotheses](PREMISES.md).

`check_exit` replays the booked swaps, tests pinned-probe compliance and checks the final connectivity. `blocked` compares the stored upper and lower prices and checks the recurrent branch's budget inequalities. It counts protected records without treating a short search failure as a barrier. The [full replay](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_13/unconditional_breakup/measure.py) computes the prices, including the exceptional delayed and recurrent paths.

The short check takes the launch, compiled residual norms, uniform minima and certified path prices as inputs. It performs no native acquisition, full placement search or spectral projector computation. It imports only Python's `json`, `collections`, `fractions`, `hashlib`, `itertools`, `math` and `pathlib`. The [separate checks](README.md#reproduce-from-the-repository-root) cover the mounted chart, detector and path calculations.
