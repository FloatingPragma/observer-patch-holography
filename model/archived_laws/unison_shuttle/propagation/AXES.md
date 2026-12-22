# How many directions can home 0 distinguish?

**Both instruments reject a single fixed direction on
L3-1020040 using all four-write windows.** On the quiet
subset only the imaginary instrument does so. The two
instruments leave a second direction unresolved there
under the joint rule.

[Plan](AXES_PLAN.md) · [Reader](axes.py) · [All matrices and tails](axes.json)
· [Alternative calculation](test_axes.py)

## 1 · One packet

Keep the [home 0 records](HOME.md), origin clock, three
meter conventions and windows. This is a separate follow-up.
Each corner contributes with opposite signs on the two
incident edges. Its contribution therefore sums to zero.
Use an orthonormal basis $P$ of the plane perpendicular to
$(1,1,1)$. This projection supplies two available channels.
The question is whether the measured response requires both.

## 2a · A test with an unknown direction

Put the rows $w_t^\top P$ of projected raw weights into $W$,
setting excluded rows to zero. Put the two components of each
measured four-write impulse in the corresponding row of $O$.
Use $D$ for the matrix of projected opening coefficients
$w_{j-4}-w_j$ and $S$ for the matrix of projected sums of
weights covering write $j$. The two instruments separately
give a contrast $W^\top O$ with the following error covariance
factors on its rows and columns.

| Instrument | Row factor | Column factor |
|---|---|---|
| Electric | $3D^\top D$ | $I$ |
| Imaginary | $S^\top S$ | $(39/25)P^\top BB^\top P$ |

As in the [local test](HOME.md), condition on the steering,
weights and underlying signals. The two factors follow by
collecting the coefficient of each independent meter error.
Whiten the rows and columns. A fixed one-direction response
implies rank at most one for the ideal matrix, even if its
magnitude and sign vary arbitrarily from window to window.
Projecting out that direction leaves two independent unit
Gaussian errors. The smaller squared singular value cannot
exceed the residual from this particular projection. Use
the upper tail of $\chi^2_2$ as a conservative test. For
zero response use both squared singular values and $\chi^2_4$.

| Start | Imaginary, all | Electric, all | Imaginary, quiet | Electric, quiet |
|---|---:|---:|---:|---:|
| 717002 | 14.034 | 64.100 | 14.279 | 64.635 |
| 818010 | 0.018 | 0.252 | 0.070 | <0.001 |
| 919006 | 4.463 | 17.102 | 5.283 | 20.017 |
| 1020040 | 22.262 | 19.794 | 17.522 | 12.851 |

Entries are the smaller squared singular values. Use the
cutoff $-2\log(0.01/32)\simeq16.142$ across the 32 tests.
On 1020040, all windows, the two tails are about 0.000015
and 0.000050. This is the only comparison in which both
instruments resolve two directions. The zero-response test
rejects on both instruments in both subsets on all histories
except 818010. [The second calculation](test_axes.py) uses
explicit windows, a nonorthogonal basis and generalized
eigenvalues. Controls include a true single direction.

## 2b · Why this leaves depth open

Two independent projections can carry information at a
single home. A scalar with a changing orientation, multiple
surface modes or a nonlinear response can give such a matrix.
The count does not determine the number of field species,
spin, photon polarizations or the dimension of space.
Across the three local edges the exact impulse has no
component along $(1,1,1)$ under the recorded incidence.
Summing electric changes over the edges therefore reads the
net transferred load under the balance law. That sum cannot
supply a third independent magnetic direction.

[Replay](../REPLAY.md#replay-the-single-home-comparison)
