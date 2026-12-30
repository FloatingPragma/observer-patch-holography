# Can the capture and a two-contact neighbourhood keep the whole change?

**In either direction, at some point in the circuit a station three
contacts from the payable task still reads a change in its bill.** This uses the
[measured six stations](README.md) of level-indexed repair v0.1.
It concerns the signed proceeds of those stations on the supplied
meter. The final law remains open.

## 2a · Read one corner while the task moves

Start immediately after the common grant to occupied X. List the
corners in order of payment, with X first. At contact \(k\) the
task is at corner \(k\), returning to X at contact six. These labels
index matched bilateral tickets. They give no duration or physical
distance.

At contact \(i+3\), for \(0\le i<4\), corner \(i\) holds one
unit and has turned its door exactly once. The payable task is at
the opposite corner. At X use the one-resident holding before the
extra grant as the reference. The [ticket
check](radius.py) finds no one- or two-contact shortcut across any
of these opposite pairs. If \(h_i\) is the local gain and the hand
returns to its initial setting after a complete turn, the **door**
part of the local discharge changes by \(h_i-h_{i+1}\) on issue.
At equal holdings the later assay can omit one grant at the payer
and one payment to the next neighbour. If this crosses the reset
door, the two assays also differ by a complete turn, whose signed
proceeds vanish by the calibration. These four corners keep the
new door through the end of the circuit. The final paid
assays read these terms at equal holdings. This comparison tracks a change
relative to the captured preparation. It does not subtract an
unmeasured circuit of the guide.

## 1 and 2b · A bound for each direction

Write the gains in the original order as \(X,L,A,B,O,R\), using
\(A=32670739\) and \(B=32670748\) here. Keep \(X=-3\),
the exterior at X at −1 and the exterior at R grounded. Full turns
give \(L+R=-8,\ O=3R+3\). Other outer gains are free. Let
\(f_i\) and \(b_i\) be the successive door changes in the original
and reverse directions. In particular \(f_0=-3-L=5+R\),
\(b_0=-3-R\) and \(b_1=R-O\). Telescoping gives

\[
4f_0+f_1+f_2+f_3=9,\qquad
b_1-2b_0=3,\qquad
2f_0+b_1=7.
\]

Thus at least one of the first four changes in the original direction
has magnitude at least \(9/7\), and at least one in reverse has
magnitude at least 1. If the same meter serves both directions the
larger maximum is at least \(7/3\). These are in D units.
On the original calibration the two maxima are 3 and 5.

Each bound is sharp with arbitrary real gains at the four free
exterior counters. Example corner gains in the original order are

| Bound attained | Corner gains |
| --- | --- |
| Original | \((-21,-30,-39,-48,-57,-26)/7\) |
| Reverse | \((-3,-6,-3,-3,-3,-2)\) |
| Common | \((-36,-64,-73,-72,-60,-32)/12\) |

If L and R must be integers with the [independently calibrated
residues](../../../photon/charged_target/converted_pair/CATCH.md) 0 and 1 modulo three, \(f_0\) is a multiple of three.
The common maximum is at least 3. Indeed either \(|f_0|\ge3\)
or \(b_1=7\). The choice \((-3,-6,-3,-3,-3,-2)\) attains 3.
The choice \((-12,-24,-27,-24,-12,-8)/4\) also attains 3 with
the original three tied outer counters. Only L and R have the added
integer restriction in this argument.

Run `python -IBS radius.py` to check the corners, restored
40-grant batches, both directions, short substitute, dark and
diverted controls. The alternative gains reprice the same recorded
tickets. They are mathematical controls. The result allows a
spatially extended response, exchange with the guide or a moving
excitation leaving a trail. It neither identifies the species nor
measures its inertial mass.
