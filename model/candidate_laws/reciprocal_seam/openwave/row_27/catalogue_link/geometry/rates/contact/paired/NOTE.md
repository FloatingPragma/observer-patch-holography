# The same reply turns both ways

**The two stations agree on the change in the returned signal. Both indicators of turn and lag reverse when the sender changes how it labels the pulses.** The emitted words, counted over both signs, and the first three stock encounters have the same distribution. The receivers can distinguish an actual change in transmission from the meaning assigned to its display.

[First experiment](../NOTE.md) · [Replay](read.py) · [Readings](readings.json) · [Independent history sum](test_paired.py) · [Finite identities](Paired.lean)

Use the [externally powered oscillation](../../../../../../row_26/catalogue_source/stress/total/retained/ledger/pump/NOTE.md) at age zero, middle placement, on **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. This is a computed control using archived contacts and fresh apparatus. Add 1360240000 to each address.

## Two ways to send one sign

Keep the same three booked encounters at 1573 toward 1594 and the same receivers 1374 and 1312. The exterior pair 1362 and 1233 can also write a unit circulation on face 77340. Its 70 exchanges return all labels. Write $(p,q)$ for the signed turn counts on 77347 and 77340. Set
$$P=(6,-2),\qquad R=(-1,5).$$

* For a positive sign, the first sender draws uniformly from $P,P,R,-R$. The second draws from $R,R,P,-P$.
* For a negative sign, reverse every word. Use both signs equally. At each count the station takes half the positive minus negative difference. Hide the ticket and keep every outcome.

Every word costs $(6p^2+10q^2)/36=64/9$ in the quadratic meter. The impulses are orthogonal to the stored oscillation. The two senders use the very same distribution of signed words before sorting by mark. Thus even a work meter that prices the two shapes differently has the same unsorted readings.

The first interval changes the voltage at contact 7 by $-4(p+q)/171$. Each receiver and that contact know both incident faces at every pickup used in this first step. Unrecorded exterior completions have no effect there. At the contact the two positive menus both give sums $4,4,4,-4$. This equality is needed only for the first three encounters. Later inputs may diverge. A pulse $(1,-1)$ is visible at both receivers and contributes zero signed reply through this comparison.

## Prediction from the local record

Let $j$ be the signed change in the third write for one positive turn on 77347, with its opposite as reference, and $\phi=-2/4617$. The [ordered three encounters](../NOTE.md) give
$$ J=j\sin(4\phi)/(2\sin\phi) $$
for **both** senders. Retaining the sign-independent histories matters. Count one gives a direct vector $D$ at each station. The first source contrast appears at count three. Its three entries in local slot order are $(1,0,-1)J/171$. The first entry is between $3.71$ and $3.74$ times $10^{-10}$ on both receivers. These are bounds on an expectation. Resolving that component to its sign needs total error below $3.71\times10^{-10}$ in electric thirds.

The direct readings are half those of $P$ or $R$ alone. Project the common reply along and transverse to each direct reading as in the first experiment. In units of $10^{-9}$ the leading coefficients are approximately

| Observer | Turn, first code | Turn, second code | Lag, first code | Lag, second code |
|---|---:|---:|---:|---:|
| 1374 | −1.10 | +2.28 | −0.91 | +7.05 |
| 1312 | +2.42 | −2.10 | −1.23 | +10.61 |

The different direct polarizations change both projections. The first arrival stays fixed and the independent local write accounts for the entire first changed vector. These coefficients do not establish an optical angle, elapsed time on a stationary clock or the gravitational origin of either. A different spatial reconstruction needs a calibrated comparison of the same emitted mark and the same receiving directions.

Run from RER with the adjacent Collider.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.rates.contact.paired
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -m "$m.read" --full --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Paired.lean")
~~~
