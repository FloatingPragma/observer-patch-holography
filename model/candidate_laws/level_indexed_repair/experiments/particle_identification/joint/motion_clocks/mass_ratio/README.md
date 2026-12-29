# A mass ratio from the same two listeners

Two listeners can compare inertial masses without knowing the conversion between their clocks. On each free coast they identify the *same two emission events* and count the interval between receptions. A common unknown relative clock rate drops out of the ratio of two recoil measurements. The Level 202 control shows how a timing change at a stationary relay can imitate a mass ratio of $\sqrt{7/3}$ even when both listener clocks receive the same pilot marks. [Native listener records](../README.md) · [Finite algebra](TwoListeners.lean)

### The four readings

Place listeners L and R on opposite sides of a target’s straight coast in a common inertial frame. Use the same positive axis from L toward R for all coasts and the incident beam. In units $c=1$, write $t>0$ and $x$ for the time and signed displacement between two emission events. Direct signals from the moving target reach L separated by $t+x$ and R by $t-x$. Any fixed delay at a given listener or along its route on the same coast cancels. A signal split at a fixed relay can instead timestamp the relay. Authenticate emissions at the moving target and bound the markers’ own impulse.

Let $n_L,n_R>0$ be measured intervals in each listener’s own units, and $u_L,u_R>0$ the corresponding unknown durations per unit. Define $R=\sqrt{n_L/n_R}$ and $C=\sqrt{u_L/u_R}$. A target with laboratory energy $H$, momentum $p$ and unchanged positive rest energy $m$ obeys $x/t=p/H$ and $H^2-p^2=m^2$. Hence
$$D=CR=\sqrt{(t+x)/(t-x)}=(H+p)/m.$$
Clock origins and the time between target emissions disappear. The target need not have an oscillator with a known or fixed frequency. A common absolute conversion to seconds is unnecessary.

Now give two independently identified targets A and B identical positive incident beam energy $E$ in that frame. For each target measure $R$ before and after an isolated collinear elastic reversal of the incident null pulse. Sum energy conservation and signed longitudinal momentum conservation: the backward null radiation contributes zero to $H+p$, so $m C\,\Delta R=2E$. Both increments must be positive with this orientation. If the two listener clocks retain the same ratio across the four coasts,
$$\frac{m_B}{m_A}=\frac{\Delta R_A}{\Delta R_B}.$$
This compares *inertial* masses subject to those hypotheses. The calibrated work to replace a capture is separately measurable. An absolute mass still takes an independent anchor. [One-station recoil theorem and conservation conditions](../../../../../openwave/recoil_comparison/radar_mass/README.md)

**A second beam gives a blind prediction.** At a different common incident energy, measure $\Delta R_{A2}$ and predict $\Delta R_{B2}=\Delta R_{A2}\Delta R_{B1}/\Delta R_{A1}$. Even the clock gain may change between the two beam experiments if it stays common within each. In exact controls with target masses 2 and 5, one initially approaching and one receding, independently constructing the outgoing four-momenta gives $(2/7,4/35)$ for the first beam and $(4/3,8/15)$ for the second. The first pair and $4/3$ predict the withheld $8/15$. Changing the gain only on target B instead makes the same masses read as 5. A stationary source on the same direct paths would give $R_{\rm rest}=1/C$ and could independently correct such a change. [Exact controls](check.py)

### What the stationary source actually recorded

On the [original Level 202 bank](../books.json.gz), receive marked emissions on X’s credits 1 and 3 at both listeners. Their pulse-interval counts are $(3,3)$, $(7,3)$, $(3,7)$ and $(7,7)$ depending on which relays have the spare resident to pay promptly. The emitter, routes and twelve matched pilot beats remain fixed. As a retrospective diagnostic, substitute the first two static settings for A’s before/after coasts and the last two for B’s. Writing $z=\sqrt{7/3}$ gives the respective increments $z-1$ and $1-1/z$. Their ratio equals $z$ on both receiving priorities and all three mark settings. These are integer-bin substitutions across separate experiments. No target recoiled, no common collision energy was measured, and there was no second beam in this archive.

A later [two-witness experiment](relay_price/README.md) measures which relay is late on a copy before emission. Its correction removes both false recoil increments in all 24 stationary-source exposures.

For physical intervals propagate clock phase, pulse identification, path drift and detector errors at each listener. If the corrected left and right interval bounds are $[l_-,l_+]$ and $[r_-,r_+]$, with positive lower limits, the raw square root lies between $\sqrt{l_-/r_+}$ and $\sqrt{l_+/r_-}$. Difference the before/after intervals, requiring strictly positive lower bounds, then divide outward. Bound the change of delay **in each one-way interval**, or directly bound its effect on the ratio: adding the same delay to both intervals preserves their difference but changes a ratio of $3/1$ to $4/2$. Free coasts on the same identified body, clock-gain portability, acceptance of the same beam energy and absent or bounded guide impulse are essential to the mass comparison.

Run `python3 -IBS check.py` here to verify the synthetic four-momenta, re-read the native receiver words and check the stationary control. From RER’s Lean project run `lake env lean /path/to/mass_ratio/TwoListeners.lean`.
