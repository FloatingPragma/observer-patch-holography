# Did the probe’s velocity turn toward C?

X sends one freely routed payment. Y receives it and later passes it to Z. As soon as Z records the arrival, Z buys a tagged report to Y, which in turn buys a report to X. On the donor-formed …788043 launch, X sent the original payment after its third marked motor receipt and received the report before its fifth. Whatever Y did between receiving and forwarding, the original X→Y→Z flight took **less than two turns of X’s own motor**. Both source bids survive the enclosing mark. All three flight positions were recorded before the reporting intervention. The bound in turns assumes X’s two graduations repeat.

## What the three positions determine

Use the [common purchased ruler](../README.md) at 96 grants and ask which velocity changes all stationary Euclidean reconstructions of these four stations must have. Call the fixed direction from Y to C positive. Imagine a line painted in this direction with its zero at Y. X and Z are both on its positive side. The probe first moved back along that line by **0.244633** work lengths, then forward by **0.401897**. These displacements follow by the cosine rule from squared distances CX, CY, CZ, XY and YZ of (382, 344, 282, 192, 191)/288. They depend on no fitted source strength or flight times.

Write the two projected displacements as −a and +b and their positive durations as u and v. Twice the second divided difference of projected position is

$$D = \frac{2}{u+v}\left(\frac{a}{u}+\frac{b}{v}\right)
\;\ge\; \frac{2(\sqrt a+\sqrt b)^2}{(u+v)^2}.$$

The lower bound is sharp given only these displacements and their total duration. With the return to X it gives **D > 0.636821 work lengths per squared X turn**. Every twice-differentiable trajectory through the three readings attains acceleration D along the fixed axis somewhere during the flight. Subtract its interpolating quadratic and apply Rolle’s theorem twice. Even a trajectory with a sharp corner must change its mean projected velocity. The acceleration of the *distance* to C is a different question. The [measured relay delays](../../../../../../leg_times/witness/motor_observers/README.md) still admit either sign for the change of mean inward radial speed.

| Clock comparison on the same formed launch | Upper bound on launch to Z | Lower bound on D |
|---|---:|---:|
| X receives the unassisted science return with its motor extended | 9 X turns | 0.03144 |
| X receives Z’s tagged report via Y | 2 X turns | 0.636821 |
| Two outward pulses from Y, if Y→Z takes at most as long as Y→X | 1 X turn | 2.54728 |

For the first comparison X’s original ten-turn motor misses a bounding mark. A continuation funds further turns at its original payer. For the second comparison B and C are silent through X’s bounding mark. Letting the reporting apparatus continue all the way to clearance can disturb the source. The last line adds a directional transit assumption and uses repeatable local phases across the enrolled radar trials.

## Did forming C cause the measured acceleration?

The vacant and directly funded controls on this launcher also have positive projected velocity changes. The same reporting test, using each control’s own purchased ruler, gives lower bounds of **0.229982** and **0.226747** respectively. Comparing lower bounds alone cannot order actual accelerations. Launcher 12 also turns in the positive direction on all three preparations. Its motor touches the formed source, so it lacks the clean source control of the …788043 trial. A source-specific attraction requires an independently weighed source, physical ranges and a differential acceleration attributable to that source. The separate [cross-source approach test](../../../../../../approach/README.md) compares two changes of radial velocity at the same initial range under an explicit transit calibration.

[Plan](PLAN.md) · [Report protocol](FOLLOWUP.md) · [Signed records](books.json.gz) · [Range and clock reader](read.py) · [Sharp bound in Lean](Projection.lean) · [Smooth trajectory implication in Lean](Trajectory.lean). Run `python3 -ISB read.py` and `python3 -ISB return_clock.py`. In the simulator environment `python -IB acquire.py` regenerates the clock records.
