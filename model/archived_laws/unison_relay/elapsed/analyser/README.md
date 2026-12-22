# The last contact separates clock readings on the same path

**Home 5 can distinguish rotations that the original detector
alone could never separate.** The first-read threshold at a
changed terminal contact is between 0.434585 and 0.434590.
The [2.9-period alternative](../AMBIGUITY.md) predicts at least
0.457012. A third angle lets the last increment differ in
each setting. The three inferred totals remain between 2.99978
and 3.00023 periods even with that freedom.

[Plan](PLAN.md) · [Fourth phase forecast](FORECAST.md) ·
[Follow-up plan](THIRD_PLAN.md) · [Two settings](inverse.json)
· [Three settings](transfer.json) · [Controls](test_inverse.py)

## 1 · One hand, three terminal settings

Use complete settlements of the unchanged [Relay law](../../law.py)
on the previously selected ordinary L0 opening 2025012. The hand
prepared at 3 first reaches a detector at 5 on write 3. Preserve
every ordinary offer and detector input on the intervening path.
Vary the preparation phase at 3, the uniform input to this read
at 5 and, in the two new settings, the lower home's offer error
on 5–15 on write 3. Change nothing after the read.

The order at 5 is 1, 19, 15. The tracked hand arrives from 19
and then experiences the last contact. Adding $d\sqrt{2}$ to
the offer error at 5 adds $d$ to that terminal port rotation
because the conversion to an opening reading is $\sqrt6$ and the
angle divides the difference by $\sqrt{12}$. The lower offer
already exceeds the higher home's. The ordering stays fixed.
Home 15 experiences the reverse turn. The offer was set at the
opening of the write. Only the action on the hand occurs last.

| Additional angle and phase | Driver | Complete deliveries | Receipts |
|---|---|---:|---|
| 0 or 3π/2, phases 0, 1, 2 | [First](runs.py) | [108](scan.npz) | [Seals](scan_receipts.json) |
| Same, phase 3 | [First](runs.py) | [36](fourth.npz) | [Seals](fourth_receipts.json) |
| π/2, phases 0, 1, 2 | [Follow-up](third_runs.py) | [54](third.npz) | [Seals](third_receipts.json) |
| Same, phase 3 | [Follow-up](third_runs.py) | [18](third_fourth.npz) | [Seals](third_fourth_receipts.json) |

Every run goes from the opening to settlement with the pinned
Collider kernel, an opposite-order replay and agreement of all
twenty deliveries. These 216 executions have 864 active writes
and 4,320 seals. They are controlled repeats of one encounter.
The readers check that through the read the words, visits, other
offers, closing and ring meters and other signs agree. The first
attempt to reuse the binary angle check for the third setting
stopped before saving a panel. It expected 3π/2 instead of π/2.
The follow-up sets the angle once for both the driver and check
and reruns the entire 72-execution panel.

## 2a · Which probabilities predict withheld signs?

Use the origin's reference interval $\pi/(6\ln3)$ per active
write. The nominal period of the slower rotation is an angle
$\pi/6$. Each positive probability is bracketed by 18 bisections
of the uniform detector input. Every sign comes from the repair
law. A single uncontrolled reading has no such resolution.
Use the first three phases $0,\pi/2,\pi$ for inference. Hold
back $3\pi/2$ and collect its thresholds separately. For fixed
path and timing the sinusoid gives $p_3=p_0+p_2-p_1$.

| Added angle | Sinusoid from first three brackets | Three nominal turns | Measured fourth bracket |
|---|---|---:|---|
| 0 | [0.482219, 0.482232] | 0.482229 | [0.482227, 0.482232] |
| 3π/2 | [0.434581, 0.434594] | 0.434587 | [0.434585, 0.434590] |
| π/2 | [0.088432, 0.088444] | 0.088434 | [0.088432, 0.088437] |

Intervals round out and nominal predictions round to nearest.
The [independent sign walk](../../trace.py) receives all signs
masked. Its predicted probabilities with the controlled inputs
give every one of the 216 actual signs. The analytic reader uses
the recorded contacts and offers and ideal calibrated operations.
It pads each measured threshold by $10^{-9}$, and uses 160-bit
interval arithmetic. This padding does not cover uncertainty in
whether the calibration describes a physical clock.

### Two settings with three common increments

Let $x_1,x_2,x_3$ range independently over $[0,2.1]$. The path
calibration and the identity
$z_s=p_0-p_2+i(p_0+p_2-2p_1)$ in each setting $s$ come from
[the phase argument](../AMBIGUITY.md). The [reader](inverse.py)
uses no fourth threshold to bound the increments. Its full cover
gives

| Quantity | Enclosing interval in nominal periods |
|---|---|
| First increment | [0.998730, 1.001294] |
| Second | [0.999755, 1.000205] |
| Third | [0.998730, 1.001294] |
| Sum | [2.999780, 3.000165] |

Expand each triplet turn into the axial and transverse projectors
and retain the doublet scalar. If $b$ ranges over binary triples,

$$
 z_s(x)=\sum_b c_{sb}\exp(i\nu_b\cdot x),\qquad
 \nu_b=(\pi/6)(b-\rho\mathbf{1}),\qquad \rho=(3+\sqrt5)/2.
$$

The coefficients multiply the conjugated triplet amplitude for
that sequence of projectors by the doublet amplitude without the
free phase, including the detector factor $-i$. The products use
the measured order. The time inside the fit enters only in the
three exponentials per term.

On every box of half-width $h$, linearize at the centre. Enlarge
each real and imaginary residual by

$$
 h^2\sum_b |c_{sb}|\,\|\nu_b\|_1^2/2
$$

using the integral remainder for a unit complex exponential.
For the real Jacobian $J$ a surviving displacement must satisfy
$J\Delta\in B$, where $B$ is this residual box. Test each row
against the coordinate bounds. When the Gram matrix is certified
invertible require $(J^\top J)^{-1}J^\top B$ to intersect the
displacement box, and its image under $J$ to meet $B$. Subdivide
every surviving box through depth 15. Retain all branches.
This is an outer cover. Individual surviving boxes need not
contain exact solutions. The three unit increments directly
satisfy every measured bracket.

### Allow the last increment to depend on the analyser

**Two settings now have a second solution.** The first two
increments can be about 1.500904 and 1.160751 with third
increments about 0.302954 and 0.397996 respectively. The
[contraction check](transfer.py) matches both complex contrasts
at the nominal solution exactly, using the four-variable version
of the [root proof](../AMBIGUITY.md). The correction at the
centre is below $10^{-11}$ and the contraction below 0.000083
on a box of radius $10^{-8}$. Both phase scans agree for every
phase. The output assignments differ.

**The third setting tests that alternative.** Keep the first two
increments common because the terminal setting is introduced at
the third opening. Permit an independent third increment for each
angle. Keep all five in $[0,2.1]$. The [joint cover](transfer.json)
uses the same bounds per setting. For each box in the first two
increments, track every remaining interval of the third in each
setting. Project the two real equations perpendicular to the
third Jacobian column, eliminating the third displacement from
the linear terms. At depths 6 through 15 test every combination
of surviving terminal intervals against the resulting three
real constraints on the common two displacements. Use the
same Gram test. Retaining independent terminal projections can
widen the cover. It cannot remove a compatible combination.

| Increments | Enclosing interval |
|---|---|
| First, common | [0.999691, 1.000333] |
| Second, common | [0.999884, 1.000141] |
| Third, separately for each angle, combined envelope | [0.999563, 1.000333] |
| Total for any setting | [2.999780, 3.000229] |

Both covers exclude a 0.01-period change of any increment or
total within their respective domains. [Analytic controls](test_inverse.py)
inject changed common and separate elapsed times. The covers
retain those times and exclude the corresponding nominal readings
on the tested components. These controls concern sensitivity of
the inverse calculation. They are separate from the settlements.

## 2b · What does this tell a traveller?

Receiver 5 can infer three rotations from the comparison of
laboratory records with calibrated port and link operations,
coherence, analyser and locked angular frequencies. The inference
assumes changing the initial phase alone leaves the timings
unchanged. Allowing the third time to depend on the terminal
offer still gives precise readings. If even the first two times
change with the later setting or each input phase has its own
clock, the joint bound no longer follows.

The opening and detector are at different homes. The result
does not synchronize their clocks, supply a range, identify
a free trajectory between contacts or show that transported
rotation measures proper time. The selected encounter supplies
a method to test such hypotheses on additional geometries.

## Replay

From the repository root use

~~~sh
python -m model.candidate_laws.unison_relay.elapsed.ambiguity
python -m model.candidate_laws.unison_relay.elapsed.analyser.inverse
python -m model.candidate_laws.unison_relay.elapsed.analyser.transfer
python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_relay/elapsed/analyser
~~~

For acquisition use the same module prefix with the drivers
**runs** and then **third_runs**. Give each the local Large Defect
Collider checkout path followed by **scan**, then run it again
with **fourth** in place of **scan**. Use a disposable checkout.
The archives include the actual phase and terminal interventions
with the repeated execution inputs fixed by their pinned drivers.
