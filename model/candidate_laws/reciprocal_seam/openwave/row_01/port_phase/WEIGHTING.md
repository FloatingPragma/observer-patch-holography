# Who chose the weight on the weak response?

**The analyst did.** The three colour ratios in the
[flagship](../../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2212-L2220)
check a calibrated combination of port readings. One set of 5,754,762
signed comparisons gives all four rows below.

The Level 13 observers compare a returned single with its held reference.
Group by the sender's port, pulse sign and one of four settings comparing
adjacent code levels. At each setting subtract the negative command's
positive-click rate from the positive command's rate. Sum these differences
over ports using weights $w_p$. Call the four sums $D_0$ through $D_3$.
The weak contrast is $D_3$. The colour ratios are
$(D_i+\cdots+D_2)/D_3$ for $i=0,1,2$.

The [reader](../../row_12/relative_charge.py#L127-L162) takes the
[calibration](../../../experiments/neutral_current/q_projection.py#L26-L54)
$w_p=1/12-v_{p,z}/4$ from the weak frame. Replacing the second term
by $-\alpha v_{p,z}/4$ selects $Y+\alpha T_3$ on this code. Each
contrast is affine in $\alpha$ with exactly the same clicks.

| Chosen α | Weak contrast | Colour 0 | Colour 1 | Colour 2 |
| ---: | ---: | ---: | ---: | ---: |
| 0 | −0.00077555 | — | — | — |
| ½ | 0.09391728 | 1.214712 | 1.199060 | 1.178119 |
| 1 | 0.18861011 | 0.363370 | 0.352576 | 0.333271 |
| 3 | 0.56738144 | −0.200312 | −0.207890 | −0.226112 |

At zero the predicted weak contrast vanishes. Dividing by its observed
fluctuation would supply a spurious unit. Only the α = 1 row quotes the
original choice. The other rows change the analysis on the same material
records. None is a trial of a changed electric writer.

For $s(\alpha T_3+Y)+tI$ the ideal ratio at $s\alpha\ne0$ is
$r=5/(6\alpha)-1/2$. A common shift cancels. Zero trace would set
$t=0$ and leave every $\alpha$ possible. **If an independent measurement**
of this electric ratio gave exactly $1/3$, it would force $\alpha=1$.
Even with that identification, intersecting the three printed simultaneous
95% intervals gives $[0.3086959,0.3663594]$, corresponding to about
$[0.96188,1.03047]$ under $\alpha=5/(6r+3)$. This conditional calculation
does not bound the source. Its connection to the analyzer remains the
[premise in the gauge paper](../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1487-L1509).

Run `python3 -B weighting.py` here. The [script](weighting.py) pins both
readers and the [count file](../../row_12/results.json) by SHA-256 and
uses rational arithmetic on the stored decimal weights and count ratios.
This is a replay of `20261201-coupled-v2` material counts, manifest SHA-256
`bf4b660be12f455ac1774f7a977636dbcfdab7c16791db9be11e1398a2606ec0`
([material identity](../../../../reciprocal_seam_history/coupled_v2/level13-material-identity.json)).
It adds no electric-release trials or Level 202 extrapolation.
