# A sender predicts the charge shift without reading the encounter

**Two local stock histograms suffice.** Observer 1941 reads its own label on fresh copies after three and five continuing writes. From those frequencies it can predict the change in the probability of a lower at observer 1969 after three writes, including a leading null. No one touches the moving labels between release and the terminal reading. A second sender can distinguish two phases that give the same charge shift.

[Predictions and exact coefficients](free_ping.json) · [Calculation](free_ping.py) · [Independent checks](test_free_ping.py) · [Held charge comparison](../row_26/first_push.md)

## 2a · The local experiment

Keep the [moving-lower pulse](material_ping.md) and its balanced exterior, Level 4, seed 2026120113, release 20261203-electric-seams-v1, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6. Use the 11-holder E guide and the unobserved D companion. This is a simulated follow-up. Count from just after A, with B next, including waits. Only the preparation, schedule and terminal measurements are supplied. In particular omit the meeting check and any mirror or extra marker.

The sender is at \(s=9-2d\), \(d=1,2,3,4\). Let \(r_t,q_t\) be the all-attempt probabilities of reading 2 and 5 there at age t. The other reading is 1. Allow unknown probability \(2p>0\) for the symmetric E mark on \(s-1,s\), with the rest blank. The normalized pulse gives \(p=.0567254869\). Independently the lower occupies 8,9 with amplitudes L,R just after A. Write
\(z=|L|^2,\ x+iy=2\bar L R\), averaged for mixtures. These parameters refer to the launch family with the matching electric records.

For d=2, the two histograms give

\[
 p=8r_3,\quad z=8q_3,\qquad
 256r_5=p[34+10z-3(x+y)],\quad
 256q_5=8+(120-20p)z+3p(x+y)-32y .
\]

This recovers \(x+y\), then y. The held test compares pulse minus blank for the lower at position \(10-d\) at age \(d+1\), on independent copies with the same lower input. Its probability change is
\[
 \Delta=\frac p{4^d}\big[(d-1)z-(x+y)/2\big].
\]
For d=2, the sender predicts it using only three frequencies,
\[
 \Delta=[256r_5-8r_3(34+32q_3)]/96 .
\]
Absolute errors at most ε per frequency cost at most \(6\epsilon\) after clipping the inferred p and z to [0,1/2] and [0,1]. The three contributions in units of ε/96 are bounded by 256, 304 and 16. Symmetric and antisymmetric lower inputs give 0 and .00354534 respectively.

### Exact check for all four separations

The calculation propagates two columns starting with the lower at 8 or 9, in both blank and marked sectors. The marked columns sum the two E positions with amplitude one each. After tracing D the weights are \(1-2p,p\) on these unnormalized columns. For each active swap S the common electric phase cancels. Multiply the columns by \(1-i+(1+i)S\) using integers and double the denominator. For a terminal yes effect with matrix H on these columns, the probability row against \((1,z,x,y)\) is
\((H_{RR},H_{LL}-H_{RR},\Re H_{LR},-\Im H_{LR})\).
The receipt gives the three rows C,B,K for \(r=pC,\ q=B+pK\), suppressing the common argument.

At \(t=2d-1\) the lower has a unique fastest path from 8. Thus \(q=z/2^{2d-1}\). At this stop C depends only on z and is strictly positive. This determines p. At \(t=2d+1\) the determinant on x,y for \(r/p,q\) is respectively

| d | Determinant |
|---:|---:|
| 1 | −1/128 + p/256 |
| 2 | 3/2048 |
| 3 | 33/524288 + 1025p/33554432 |
| 4 | 17/2097152 + 615p/536870912 |

These never vanish in the declared range. The checks compare every coefficient with independent full-generator propagation and evaluate the held effect directly. Through age \(2d\) the backwards cone of the home holder misses 9. The initial relative phase cannot affect any home label by then. Thus the second stop is the earliest phase-sensitive home histogram on these launches. One three-outcome histogram cannot identify all three lower parameters even with p known, since its two independent probabilities are affine on a ball of mixtures.

## 2b · What does the colour record time?

At d=3, sender 1942 can omit the charge question entirely. With \(c_t=r_t/p\), the four relevant colour rates satisfy

\[
 c_1=1/2,\quad 128c_5=16+z,\quad
 8192c_7=660+396z-11x-93y,\quad
 8192c_8=1031-62z-3x-15y .
\]

The last two phase rows have determinant −114 before division. For \(R/L=1,i\) with \(z=1/2\), the held change is identical at \(p/128\). So is the [first paired return](material_ping.md). Yet \(r_7\) differs by \(82p/8192\), about .000568. Absolute errors below .00028 per rate resolve the difference. Alternatively the linear combination of \(r_1,r_5,r_7,r_8\) with weights
\((-120647/3648,5146/57,-128/19,2624/57)\)
predicts Δ with error below \(177\epsilon\) for positive ε. The tested sensitivities are resolution requirements.

This is a local phase and charge comparison on a free release. A 2 at home could have stayed there, or left and come back through interfering paths. The onset times here describe differences in statistical responses. They do not identify a first return on an individual trial. Inferring a proper flight time, physical distance or change of light propagation from these records would require additional calibration.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m "$m.free_ping"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_free_ping"
~~~
