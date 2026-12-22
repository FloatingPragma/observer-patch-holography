# Can the clock imitate an added phase on a crossing?

22 December 2026 · Duet L0 · 2a · OW-02 and OW-30

**Three independent delays separate an offset on the 0→1 trip from
three local clock rates.** The two ready probabilities without any
delay admit a competing offset of +.7 radian exactly. With the
delays, all three measured rates are .0625 and the extra relative
phase is zero in the native calculation. The clock rates are outputs.

[Calculation](gradient.py) · [All settings](gradient.json) ·
[Opening and detector](AXIAL.md). From the repository root run

~~~sh
.venv/bin/python -B -m model.candidate_laws.duet.openwave.impulse.gradient
~~~

## How to read four angles

Use the funded opening of the [axial test](AXIAL.md). Keep the
two choices at 1, a quiet face or an axial hold. In each case
read 1's next ready probability immediately after the nonaxial
1–2 hold. Between generation at 0 and the end of the final
hold there are four ticks on the succession of holder clocks.

| Interval | Holder | Price | Base marks | Extra mark in that setting |
| --- | ---: | ---: | ---: | --- |
| A | 0 | 3.5 | Crossing 0→1 | Face 5 just before crossing |
| B | 1 | 3 | Receipt of the reserve half | Face 0 just after crossing |
| C | 1 | 3.5 | Face or axial hold, then 1–2 hold | Face 1 after receiving the half |

Read the base, then add each mark separately. Hold out all three
together. All requested comparisons have immediate approval. A
receiving single at 0 gives phase 4 and any work answer. The
retained fraction is at least .077 of scheduled trials. A
continuation to settlement is checked for either final ready answer
in the native runs. These are conditional probability calculations.

Assume a common phase per holder ready answer at each listed
price, including on the added face. Denote those phases by $A,B,C$.
An extra step $\phi$ from ground to the excited plane occurs on
departure to 1. Use the [two calibrated turns](AXIAL.md) to recover
the total angle, putting all temporal phase inside the unknown.
The only attenuation inputs are the independently measured sharp
ready probabilities at prices 3 and 3.5. Multiply the ground-to-
excited amplitude ratios once for each listed price exposure.

Write $z=e^{i\theta}$ for the recovered cosine plus $i$ times the
recovered sine. Positive $\theta$ means a factor $e^{-i\theta}$ on
the excited plane. The base and the three individual delays give

$$
z_0=e^{i(A+B+2C+\phi)},\quad
e^{iA}=z_A/z_0,\quad e^{iB}=z_B/z_0,\quad e^{iC}=z_C/z_0 .
$$

Hence $e^{i\phi}=z_0^5/(z_A z_B z_C^2)$ and the held reading is
$z_A z_B z_C/z_0^2$. All angles are modulo a full turn.
The reader predicts both raw ready probabilities for the held
comparison before checking its angle.

## A control hidden by the base comparison

In the sensitivity control add .23, −.13 and −.4 radian to the
three respective rates and +.7 to the crossing. Their sum with
the above multiplicities is zero. The two undelayed detector
probabilities and their selection weights agree with Duet.
The delayed records distinguish the two accounts.

| Inferred quantity | Native | Control |
| --- | ---: | ---: |
| A | .0625 | .2925 |
| B | .0625 | −.0675 |
| C | .0625 | −.3375 |
| Extra step | 0 | .7000 |
| Held total | .4375 | .1375 |
| Held ready, face, double | .816410 | .817727 |
| Held ready, axial hold, double | .818291 | .818693 |

Reversing the initial signs recovers the same four angles from
different ready readings. Each inversion has least singular value
above .030. The sharp response separation exceeds .051 and the
norm factor in the ground equation is at most one. With fixed
calibrations, absolute error $\epsilon$ on each raw probability
therefore contributes at most
$\arcsin(\sqrt{2}\epsilon/(.030\cdot.051))$ to each angle in the
small-error regime. At $\epsilon=10^{-5}$ the nine contributions
to the offset sum to less than .084 radians. No sample precision
is claimed.

The common-rate assumption matters. A step unique to the departing
question can be moved into $\phi$ without changing any reading,
since both act on the same two score sectors and the intervening
axial pulse commutes with their relative phase. An uncalibrated
turn at 1 is another alternative. This test isolates a relative
offset under the displayed assumptions. It supplies neither a
spatial wavelength of the full wave nor an inertial momentum.
