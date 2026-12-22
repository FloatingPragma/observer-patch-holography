# Does the terminal source predict slower clocks?

**The signs are consistent with zero additional shift.** They
exclude some large changes in two specified clock profiles. They
leave both trial source depths possible. The experiment tests
a phase accumulated during delivery. It gives no estimate of
a gravitational constant.

[Plan](PLAN.md) · [Reader](read.py) · [Results](results.json)
· [Independent calculation](test_clock.py) · [Ambiguity of depth](DEPTH.md)

## 1 · Which records belong to which observer?

Use the same 32 [measured settlements](../fringe/README.md).
Each owner has an extra local sign on sealing. It can disclose
that sign and its own version check. The other receivers cannot
read the sign from their shared active survey. Verify the actual
routes and seals. Keep one sign per owner. All 80 homes in each
history have 12 further writes from active close through seal.

The source profile is a function of the added reports. Use the
weighted linear return fractions at normalized edge midpoints
and the weighted dark readings at corners. Omit central energy
and nonlinear corrections. Hold those observed numbers fixed.
Take unit directions of face centres for the clocks. As a
trial [inverse-distance kernel](https://arxiv.org/pdf/gr-qc/0606096#page=4)
sum each weight divided by its Euclidean distance to the clock,
assigning every source radius 1 or 1/2. Remove the home average
on each settlement. Divide by the panel maximum absolute
difference for each radius, 4.9201 and 1.7776. The resulting
profiles $z$ have correlation 0.902. This is a panel calibration.
No individual has access to all 32 preparations.

## 2a · Predict the sign before disclosing it

The last read resets the local hand to the same preparation
for either sign. Every exchange requires a read. From that
reset, or the opening, apply the recorded local turns and
the [free step](../../unison_spindle/law.py) through the last
active write. The three projected amplitudes $a,b,c$ correspond
to the stationary and moving triplet components and the doublet.
Use the prescribed active reference increment $\pi/(6\log 3)$
and nominal delivery increment. Test a relative clock rate in
the spirit of [differential clock comparisons](https://arxiv.org/abs/1702.06761).
For $D=12$, $\theta=\pi/6$, $r=(3+\sqrt5)/2$ predict

$$
p(+)=|a+b\exp[-i\theta D(1-gz)]+c\exp[-ir\theta D(1-gz)]|^2 .
$$

The nominal free turn is part of Shuttle. At $g=0$ the slow
delivery phase completes a full turn. The comparison assumes
the active phase branch, stationarity, fixed propagation
intervals, detector and temporal reference. A different
propagation delay can mimic a rate change. A change in when
a message first becomes readable can also imitate a timing
shift in a threshold detector. The [Spindle comparison](../../unison_spindle/signal_time/README.md)
tests this distinction separately. Here $D$ is fixed by local
delivery records. No readability threshold is used.

There are 573 positive signs out of 2,560. The nominal mean is
579.28 with standard deviation at most 26.40 allowing paired
dependence. Stopping the hand during delivery costs 1,255.93
in the paired log score relative to the nominal rate.

| Source radius | Retained interval for $g$ | Nominal log advantage at +0.01 | At +0.05 | At +0.10 |
|---|---|---:|---:|---:|
| 1 | [−0.0638, 0.0650] | 0.202 | 3.273 | 12.013 |
| 1/2 | [−0.0554, 0.0450] | 0.539 | 6.321 | 21.040 |

## 2b · What the comparison rules out

Condition on paths, source readings and reset locations.
Do **not** condition on the other arm's active hand outcomes
or their digests. Among the matched hand draws 1,113 seal
draws also serve as active draws on the other branch and
167 serve both seals. Within an arm use the product of
Bernoulli likelihood ratios, nominal over trial. Take the
geometric mean across each pair. By Cauchy–Schwarz the
expected value under the trial is at most one. Multiply
over independent starts. Invert at log score $\log 200$
for joint 99% conditional coverage across both profiles.

The table retains every bin that could pass on 1,000 bins
over $[-0.10,0.10]$. For each outcome probability $y$,
bound its log above by its tangent as a function of $y$,
then bound the change of $y$ by its slope at the midpoint
and the maximum absolute second derivative from the three
phase differences. Use the summed slope before taking its
absolute value. These are padded floating point calculations.
The reverse test averages trial-over-nominal ratios over
nonzero grid points and depths. Its log score −1.435 is
below $\log 100$.

The intervals concern the measured templates, including
their sampling errors as part of their definition. They
do not constrain a universal response to true source energy.
Even perfect exterior comparisons can fail to locate the
source [without more restrictions](DEPTH.md). An independently
located interior clock or a different calibrated ranging
comparison could supply new information.
