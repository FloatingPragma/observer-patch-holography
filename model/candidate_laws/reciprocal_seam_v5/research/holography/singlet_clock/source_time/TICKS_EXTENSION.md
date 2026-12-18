# Reading through an unknown reset duration

The first four variable returns passed the later-tick check and
failed the extra service. Keep [that comparison](TICKS_PLAN.md).
Add one immediate stop after a single complete **pair**, whether
it ticks or not. Use its measured complex response $A$ and the
two first-tick responses already recorded.

**2a · Bound the clock rate.** Let $U$ be the electric phase factor
for a whole pair. Allow its distribution to depend on the pair
outcomes. On equal polar reports let $B$ be the unconditional
weighted sum of $U$, and $E$ the corresponding signed sum with
minus for a nonzero transverse step. For an extra phase $x$ on
every pair and first-tick response $F_x$, the return calculation
gives

$$
 Q_x=\left(\frac{1-Ax}{1-F_x}\right)^2
     =\frac{1-Bx}{1-Ex}.
$$

Solve for $B,E$ using the two settings. Use $|A-B|\le d$
and $|B\pm E|\le1-d$ to bound the polar disagreement
probability. Keep pairs independent, the two transverse steps
symmetric under interchanging rounds, and the fresh fair bits
independent of the polar labels. No branch cost enters the
inverse. Test a flat response and a broad phase distribution.

**2b · Independent prediction.** On new copies add twice the
measured extra delay after every pair. Predict the three terminal
frequencies at tick one before opening them. Include all twelve
preparations. Check the original polar probabilities and separate
paired tapes. Use three questions each for the new pair stop and
the twice-delayed stop. With the original 188 frequencies this
gives 260. Use 320 for the simultaneous bound throughout.
