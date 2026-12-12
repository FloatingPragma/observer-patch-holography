# Did propagation change after the second exchange?

The receivers at faces 5 and 155 see different changes in optical phase. They can check whether the second receiver needs an extra delayed signal even if neither knows what the source emitted. **All six simulated pairs agree with unchanged transmission to 155**, using 5 as the reference and the calibrated paths below. The same test recovers an inserted copy delayed by 44 records. One more record of delay puts that copy outside this comparison.

[Two exchanges](../NOTE.md) · [Receiver records](../readings.json) · [Exact pilot calculation](whole.py) · [Results](whole.json) · [Finite implications in Lean](Filter.lean) · [Tests](test_transfer.py)

## Remove the unknown emission

Owner 263 takes a colour around face 5 and returns it. Owners 0 and 256 exchange at comparisons 8 and 16. The two receivers compare magnetic means on their own records 0 through 48, paired by the declared c3 schedule with c6 clocks. Use both the complete turn and the derivative at zero illumination. Each has three preparations, the ordinary opening, the extra work missed by one weak encounter and the equal-work control. These are the [same simulated trials](../measure.py) on fully enrolled Level 4, release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256
<code>dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a</code>.

Write $s,t$ for the two readings and $u,v$ for their direct pulses without the exchange. The pilots $g,h$ are the two responses to a unit electric write on 0–256. The replay calculates all four calibrations from the c2 field step with integers in units of $45^{-n}$ at mark $n$. A star denotes causal convolution, $(g*J)_n=\sum_{i=0}^n g_i J_{n-i}$. If this contact is the only additional emitter, linear propagation gives

$$
s=u+g*J,\qquad t=v+h*J.
$$

The common current $J$ can depend on previous returns. Neither its magnitude nor its timing enters the following comparison. Form

$$
x=h*(s-u)+g*v,\qquad y=g*t.
$$

Then $x=y$ by commutativity and associativity. This works at every finite prefix. If the entire second reading is changed by a causal, time-invariant linear filter $F$, the comparison gives $y=F*x$ instead. The reference channel and the four calibrations must stay fixed. The largest recorded discrepancy $|y_n-x_n|$ across the six pairs is below $4.2\times10^{-14}$ in the filtered means.

## Which delays can the receivers distinguish?

The first four entries of $x$ vanish. The nonzero entry at 4 comes from $g_2v_2=(-1/27)(1/27)$ before the material exchanges can contribute. This onset belongs to the filtered comparison. The original pulses begin at 1 and 2. At entry $4+k$, the unknown coefficient $F_k$ multiplies $x_4$ and all earlier coefficients are already determined. Through entry 48 this fixes **45 coefficients, lags 0 through 44**. The Lean proofs of prefix elimination and cancellation check the exact implication. They assume the indicated channel equations.

For the recorded means the replay bounds every coefficient's departure from the identity filter by **$2.5\times10^{-8}$**. These coefficients are dimensionless weights on delayed copies. The control keeps three quarters of the signal and adds one quarter at lag 44. The same bound holds around those target coefficients. A component at lag 45 first contributes at entry 49 and is invisible here.

A separate two-coefficient check uses entries 32 and 39 to recover $a,b$ in $y_n=ax_n+bx_{n-1}$. It gives $b$ within $3\times10^{-13}$ of zero, or of $1/4$ when a quarter of the second receiver's pulse is delayed by one mark. The rounding allowance on either coefficient is below $5.4\times10^{-12}$. Residuals on the full traces stay below $8\times10^{-14}$.

[Subtracting the ordinary opening](compare.py) removes the large direct pulse. The [four difference traces](records.json) still recover the one-mark control with coefficient uncertainty below $1.2\times10^{-5}$ using the rounded pilots. The chosen samples 46 and 48 maximize the absolute two-row determinant of the reference. Additional signed currents at the same contact cancel.

## Error and scope

Rounding a magnetic mean to $10^{-13}$ contributes at most $e=5\times10^{-14}\max(\|g\|_1,\|h\|_1)<1.334\times10^{-13}$ to either whole-pulse comparison. Keep the four structural zeros fixed. Let $X,Y$ be the remaining 45 recorded entries and $H$ the finite causal inverse of $X$. The replay verifies $H*X=(1,0,\ldots,0)$ in rational arithmetic and finds $K=\|H\|_1<92926$. For target $F_0$ and actual filter $F$, on this prefix,

$$
\|F-F_0\|_\infty\le
\frac{\|H*Y-F_0\|_\infty+Ke(1+\|F_0\|_1)}{1-45Ke}.
$$

Indeed, the errors in the two records contribute at most $Ke(1+\|F\|_1)$ after inversion. Use $\|F\|_1\le\|F_0\|_1+45\|F-F_0\|_\infty$. The bounds cover reporting precision conditional on the calibrations. They omit numerical errors in generating the original means, finite sampling and detector noise.

Changes that can be absorbed into a common contact current remain indistinguishable. Several independent emitters, changes to both calibrations or a time-varying path require other tests. This comparison gives no independent proper clock rate or bearing. OW-27 still needs a single geometry for the same weighed source predicting a gravitational time comparison and a bent bearing.

From RER with the adjacent Collider checkout and the Lean dependencies built, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.revisit.transfer
python -B -m "$m.whole"
python -B -m "$m.compare"
d=model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source/stationary/revisit/transfer
python -B -m pytest -q -p no:cacheprovider "$d/test_transfer.py"
f="$PWD/$d/Filter.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
