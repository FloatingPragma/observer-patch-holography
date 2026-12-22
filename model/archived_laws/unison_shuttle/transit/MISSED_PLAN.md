# Can the appointment order carry all the measured signals?

**1 · Preparation.** On the four ordinary [Shuttle L3 surveys](PHASE.md)
take home 0 after seal, verified at 1279. Same origin clocks at
$\pi/(6\log3)$ per active write, using aligned labels only.
The loop and electric scores and a six-anchor order obstruction
are already known. Fix this comparison before looking at any
restricted scores. No new simulation or altered records.

On each write $t=2,\ldots,T-1$ use the last odd contacts at
both ends as in the phase test. Condition on their relative
winner signs, leaving one fair global sign per nonempty write.
No terminal choice can change the current stop flag. Compare
the two possible orders of appointments on the next write.
One is recorded. For the other, flipping the selected signs
changes only the endpoint loads and the closing readings of
those edges. The difference in each selected closing is minus
its winner sign in the lower home's frame. Compute the alternative
order from the same priority rule. This is a calculation of
possible routes under the law. No second detector data are
generated or scored.

**2b · Contact hypothesis.** Mark the selected endpoints at the
end of write $t$. In each next order, a comparison makes both
homes marked if either was already marked. Retain a corner if
there is a reporting home still unmarked after all contacts
in **both** orders. This condition is unchanged by flipping
the common sign. The local contact hypothesis tested here
requires the distribution of a common report at each such
corner, jointly over retained corners, to be independent of
the common sign. Additional dependencies from appointment
information or the field can defeat that hypothesis.

**2a · Direct and conditional comparisons.** Write
$u_v=\sum_e r_{ev}R_e$ for the signed sum of selected winners
around ring $v$ with stored orientation $r$. Use retained
corners only. Keep all occurrences with nonzero $u$.
For a same-write control take
$S_t=\sum_v u_v(2\Im A_{vt}-3\Im D_{vt})/5$ on triplet and
doublet traces. For the next write use the same expression
at $t+1$. Use the two raw scores without any phase correction.
Under independence each changes sign with the common sign
at fixed reports. For each score average the products of
$\exp(\lambda S_t)/\cosh(\lambda S_t)$ for both signs of
$\lambda=2^{-j}$, $j=2,\ldots,9$, over two durations, the
first 63 source labels and all eligible labels. Keep only the
mixture as a test. Use a 0.01 allocation across the eight
independence tests, including the four same-write controls.

Independently use the calibrated central phase to estimate
the ideal response to the flip. The two trace means would
acquire factors $e^{-iu_v/9}$ and $e^{iu_v/6}$. Take the
measured estimate of the oriented difference of the imaginary
combination, multiplied by $u_v$, summed and divided by the sum
of $u_v^2$. Use the exact linear meter covariance. Use 0.01
across four two-sided bounds, conditioning on the steering.
Name the dependence on the central phase law. The statistical
independence test has no such turn hypothesis in its score.

Neither comparison identifies signal speed or the physical
absence of causal contact. A common value recorded by many
homes is counted once.
