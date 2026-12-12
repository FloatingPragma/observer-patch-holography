# Does the pulse need a separate delay?

**Both recorded turns and the first arrival predict the second arrival using just the two material lines.** A second frequency-independent delay of the same spatial form would be identifiable in this limit. The calculation leaves no such residual. This test asks what accounts for the signals in [this passage](../flight/NOTE.md).

[Plan](DESIGN.md) · [Detector](separate.py) · [Means](readings.json) · [Checks](test_separate.py) · [Clock](../clock/NOTE.md)

Use B and C's wave-normal readings on two packets and B's first arrival shift. Predict B's second shift. All four comparisons come from [causal integration](../flight/causal.py) of the receiver, saved in [traces](../flight/traces.json). Keep the supplied exposure scale, field calendar, limits, equal placement and normalization of the thin row. Allow the phase change $i\nu A(\nu)/R$ to contain an arbitrary constant and two lines with independent strengths,

$$
 A(\nu)=d+\frac{b_X}{1-(\nu/X)^2}+\frac{b_Y}{1-(\nu/Y)^2}.
$$

Only the two gaps $X,Y$ are calibrated from the isolated receiver. Scale a measured turn by $-\beta/c$ after removing the known range and exposure factors. The result is the mean of $A$ weighted by frequency squared. The arrival reading is the mean of $A+\nu A'$. For a constant these coincide. For a line with $z=(\nu/X)^2$ or $(\nu/Y)^2$, use $1/(1-z)$ and $(1+z)/(1-z)^2$ respectively. Both averages include the squared envelope.

With $1.68676<s<1.68677$ as checked against the isolated calibration, the determinant lies between **−0.000475 and −0.000474**. The [rational check](separate.py) integrates 32 powers of $z$ starting at zero. With scaled band coordinate $t$ the weight is proportional to $(1-t^2)^{10}$ on $[-1,1]$. Its consecutive even moments have ratio $(2j+1)/(2j+23)$ by integration by parts. All series coefficients are positive. Bound the remainder by the complete geometric tail or its derivative at the largest $z$ in each band. This certifies independence conditional on the calibration interval.

In the limit the [two-line formula](../flight/LIMIT.md) has this form with $d=0$. Uniqueness therefore fixes $d=0$ from these readings. In the causal replay $b_X=-9.4950\times10^{-6}$ and $b_Y=7.2662\times10^{-5}$. The inferred $|d|$ is below $4\times10^{-14}$ and the held arrival differs by less than $3\times10^{-16}$ in scaled units, also on adding the imaginary input. The held reading is from the same simulation. These discrepancies are numerical.

A control adds $10^{-5}$ to each scaled detector, the signature of a nondispersive shift with the same inverse-impact law and transverse gradient. The inversion recovers it. With exact gaps and bands an error of at most $e$ per scaled input can cost $971.51e$ in the inferred constant. Errors in the gaps, geometry and spectral weights need separate propagation. Two very low bands would be nearly redundant. At low frequency the material response itself resembles a constant delay. This separates an additional term in the mixed source and placement response. It says nothing about terms independent of placement or about other realizations of gravity.

Run from RER.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.autonomous.dispersion
python3 -B -W error -m "$p.separate" --verify
~~~
