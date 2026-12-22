# Can the hand turn between contacts?

**On one ordinary Thread history, giving any positive part of the last
active turn to time after the first contact changes the predicted sign
probability at home 18.** This statement fixes the 46 subsequent delivery
turns. Increasing each of those by about 0.14% can hide a division into
thirds exactly. The single observed minus sign is compatible with both
predictions.

[Local record](measurement.json) · [Receipt check](receipt.py) ·
[Interval calculation](proof.py) · [Bounds](bound.json) · [Tests](test_slot.py)

## 1 · 2a · The actual readings

This is a retrospective example from [ordinary start L3-1573002](../last_clock/README.md).
We looked among owners with one active write after their last reset for
a pulse order sensitive to timing. No new settlement or pulse was used.
The [archive manifest](../compass/view/manifest.json) identifies the
full run. The extract checks the files, active commitments and delivery
to 18. The compact reader rebuilds 18's last two commitments from its
version at 73 and the previous neighbour references. It checks the result,
the private sign and its seal against the published [owner records](../last_clock/owners.json)
and [commitments](../last_clock/owners.npz).

* At close 74 home 18 records words 12, 40, 40, reads minus and resets.
* Its last active write, 75, records 40, 40, 40 with 19, 30 and 289.
  Both incoming loads are single at each comparison. Its hand stays at
  home with no further active read. The opening differences divided by
  $\sqrt{12}$ give angles −0.54212334, −1.18207560 and 0.91140913
  radians on ports 0, 1 and 5. The calculation uses the full recorded
  binary values.
* The last packet arrives at 120. Home 18 reads minus at seal 121.
  Other homes can compare the active records. The seal sign is private.

## Which timing changes are distinguishable?

One write advances the modular reference by $\pi/(6\log 3)$. Use the
[Spindle generator](../../unison_spindle/law.py) $G$ and let
$F(t)=\exp(-i\pi tG/6)$. Keep the reset, analyser, measured [pulses](../../chime/ports.py)
$U_0,U_1,U_5$, order and total free turn of write 75 fixed. Compare
instantaneous pulses placed at cumulative free turns $0\le a\le m\le b\le1$.
In Thread all three follow the free turn, so $a=m=b=1$. The alternatives
are forecasts conditional on this record.

The middle gate $U_1$ commutes with $F$. Its triplet generator annihilates
the free axis and preserves the perpendicular plane. On the doublet the
free generator is scalar. Thus moving the middle pulse within the two
outer pulses leaves this sign law unchanged. With $L$ delivery turns and
$\psi=(1,0,0,1,0)/\sqrt2$, the positive probability is

$$
p_L(a,b)=|\psi^* F(L+1-b)U_5 U_1 F(b-a)U_0 F(a)\psi|^2.
$$

For $L=46$, write $p=p_{46}$. The following bounds hold **on the entire
ordered triangle**, including coincident pulses.

$$
\begin{aligned}
0.0226(b-a)+0.0344(1-b)
&\le p(a,b)-p(1,1) \\
&\le 0.0321(b-a)+0.0491(1-b).
\end{aligned}
$$

Consequently exact agreement with the native probability forces the
entire free turn before the first contact. Even a random split with
positive chance of $a<1$ would increase the conditional probability,
provided the detector draw follows the stated law for each split.

**Verification.** The free triplet has eigenvalues 0 and 1. Expanding
its three turns with their two spectral projections leaves eight terms
with frequencies $(h-k,k-f)$ in $(a,b)$ for $h,k,f\in\{0,1\}$.
The doublet contributes one constant at fixed total duration. The
[calculation](proof.py) differentiates this finite amplitude and uses
144-bit ball arithmetic on 528 closed boxes of side $1/32$ covering
the triangle. It encloses $-\partial_a p$ in $[0.0226,0.0321]$
and $-(\partial_a+\partial_b)p$ on the diagonal in $[0.0344,0.0491]$.
Integrate first from $(a,b)$ to $(b,b)$ and then to $(1,1)$.
A separate five-component calculation checks the gates at three middle
positions and the two derivatives on a grid.

| Pulse placement within the active turn | Positive probability, outward bounds |
|---|---:|
| After one full turn | 0.2788–0.2789 |
| After 1/3, 2/3 and 1 | 0.2967–0.2968 |
| All before the free turn | 0.3221–0.3222 |

The first probability reproduces the [earlier forecast](../last_clock/view/hashes.json)
within $10^{-11}$. With these inputs a single binary result changes
the probability of any decision by at most 0.0491 between the native
and any split forecast. The equality test concerns conditional
distributions. One outcome cannot determine the split.

## 2b · A control and the limit on ranging

Retain all 46 recorded delivery writes but allow a common change in
their free rotation. For thirds, $p_L(1/3,1)-p_{46}(1,1)$ lies between
0.0001 and 0.0002 at $L=46.065$, and between −0.0002 and −0.0001
at $L=46.066$. Continuity supplies an exact match for the terminal
sign distribution at some intervening rate $L/46$. This control
concerns one owner. It gives no simultaneous fit to other owners.

A universal positive time per contact gap would need to explain this
stationary comparison if that time advances the free hand, active
totals are fixed and delivery has the reference rate. No material
transfer occurs here on 75. A time assignment restricted to moving
hands could behave differently. These data provide no calibrated
physical duration between the contacts.

For the [ordinary returns](../one_write/ORDINARY.md), timing a physical
signal still requires identified send and return events on a calibrated
clock, a measured or bounded turnaround and other delays, and a travel
rule linking the signal to distance. The [clock and echo proposition](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
uses a light return after subtracting turnaround. The [proper-time theorem](../../../../Lean/Time/ProperTimeCalibration.lean)
takes a unit timelike history as a hypothesis. The [material delay bound](../paired_clock/Delay.lean)
shows how an independent upper limit on nonflight time could force
positive range. None of those calibrations follows from the contact
count here.

## Replay

From the repository root with NumPy, SciPy, python-flint and pytest,

```sh
m=model.candidate_laws.unison_thread.slot_clock
d=model/candidate_laws/unison_thread/slot_clock
python -m "$m.proof" | cmp - "$d/bound.json"
python -m pytest -q "$d/test_slot.py"
```

With the original full archive, verify the extract separately.

```sh
python -m "$m.receipt" ../runs/thread-compass-157 | cmp - "$d/measurement.json"
```
