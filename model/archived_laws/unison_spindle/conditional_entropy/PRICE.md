# Can one observer test the conversion from entropy to area?

**Yes, for a specified decoder.** On L2-824093 the corrected
scalar cost differs by $0.10039\pm0.09895$ between two groups
after matching their entropy slopes. Any common proportionality
would give zero. This is the only individual exclusion in 176
histories. The ordinary area comparison on that sphere includes
zero. Neither test measures proper area directly.

[Initial design](STOCK_PLAN.md) · [Readings](surface.json) ·
[Follow-up](PRICE_PLAN.md) · [Single histories](price.json) ·
[Independent calculation](receiver.py) · [Result](second.json)

## 2a · Which readings change?

Use the [same preparation and clocks](README.md#the-count-in-the-transactions).
In the central contact subtract the midpoint of the two possible
transfers from the closing minus opening average. Add back the
measured loop force. Its expected value is $+1/2$ or $-1/2$
according to the observed winner. The sign used for prediction
cancels the common electric mean at the opening and is independent
of the errors in the average, closing and loop.

The [meter check](../diamond/fair.py) uses variance 6 for the
electric difference plus the projected loop variance. Over
13,621 selected contacts the fitted gain is 1.004 to three
decimals, 23.21 standard errors from zero and 0.10 from unity.
The eight angular components together give 2.64 from zero and
the direction rotated by a right angle gives $-1.62$. Neither
angular test resolves a signal at the simultaneous threshold.
The 305 three-contact cases alone give 3.71 on the central
edge, also unresolved. The edge comparison checks sensitivity
to a transfer. It cannot establish a geometric response.

## 2b · Predict the cost at the same cut

Assume the [first radial modes and clock](../regular_ball/WAVE.md),
ordinary volume held fixed and the [weak scalar constraint](../diamond/AREA.md).
For the ordinary and surface-corrected areas use respectively
$J_{1/3}=K_{\rm wave}+I-T/3$ and $J_1=K_{\rm wave}+I$ in the
notation of that calculation. Here $K_{\rm wave}$ is a field
integral, distinct from the logarithmic number of completions.
The predicted first area correction at fixed volume is $-J_s/2$
per unit coupling. The test also assumes the area of a mixture
is the mean of the branch areas. Applying a quadratic cost to
the mixed mean would be a different proposal.

Write $G=J_{\rm quiet}-\mathrm{mean}(J_{\rm exposed})$.
The [stock derivative](README.md#what-the-count-proves) and
[stationarity](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2360)
would require $G=-\lambda k\log(2)/\pi$ at the inherited
price with $\lambda=6h\kappa/v$. Thus for *any* common
conversion the predicted $G/(k\log 2)$ is constant. Here
$k$ counts children. The comparison treats one set of local
transactions as the complete changing entropy for this
whole-ball variation. The law has yet to justify that assignment.

### One meter reading per cut

Use the central and child load rules to determine each possible
gain vector and subtract the actual vector. Call the result
$\delta_a$ for branch $a$. No other transaction on this write
changes. Since the source generator is central within each
block, the [step](../../unison_loom/connection.py) translates
the conditional closing mean by $\delta_a$ and rotates the two
complex traces at the following opening by $\theta_a/3$ and
$-\theta_a/2$, with $\theta_a=h\delta_a C$ for oriented
incidence $C$. The first write, which prepares the links, is
excluded. These are identities for predictions on the two
branches. All observations belong to the branch that occurred.

The [calculation](surface.py) projects the measured closing
onto the eight angular vectors $P$. It rotates the same four
real trace readings, takes $0.4$ times the first imaginary part
minus $0.6$ times the second, and projects onto the oriented
corner vectors $V$. Each resulting block has the correct
marginal error law for its branch. The electric covariance is
$3I$ and the cross covariance of loop blocks $a,b$ is

$$
 3V^T\operatorname{diag}\left(
 \frac{4\cos((\theta_a-\theta_b)/3)+9\cos((\theta_a-\theta_b)/2)}{25}
 \right)V.
$$

Identical marginal quadratic biases cancel from $G$. Let
$D$ be the Hessian of $J_s$ with the electric coordinates first.
Form $b=D_{EE}P^T(\delta_{\rm quiet}-\bar\delta_{\rm exposed})$
using column vectors. Project the opening average plus the midpoint
of the quiet and mean exposed gain vectors onto $P$ to get $p$.
Use $w=p^Tb/\|b\|^2$. Conditional on the differences and opening
averages, the weights and the active stop are fixed. The
outcome errors in the closings and next loop readings are
independent across cuts under the ideal instrument. These
outcomes never select a weight.

### Opposite costs for the same sign of entropy change

Separate positive and negative $w$. Use $|w|$ in each group.
The intervals below are for the weighted sum of $G$ in each
group, in the model's cost units. Each row concerns only
two-contact cases.

| Sample | Area | Positive forecast | Negative forecast |
|---|---|---:|---:|
| Earlier 168 | Ordinary | [5,883, 11,102] | [−13,043, −7,833] |
| Earlier 168 | Corrected | [6,785, 10,926] | [−13,003, −8,791] |
| New eight | Ordinary | [−165, 1,441] | [−1,396, 283] |
| New eight | Corrected | [60, 1,255] | [−1,211, −6] |

These outward-rounded bounds are simultaneous under the stated
noise model. The three-contact cases on their own are inconclusive
for both areas on both panels. The sign groups use different total
weights. The prediction requires the same sign whenever there is
one common nonzero price.

### A comparison on a single sphere

In each group divide the weighted cost by
$\sum |w|k\log 2$, then subtract the second ratio from the
first. [This contrast](price.py) must vanish even if the
common factor is free. Combine the variances and squared
matrix norms of the two independent groups before computing
one uncertainty radius.

For a weighted quadratic $y^THy+b^Ty+c$ with error covariance
$RR^T$, use the [simultaneous bound](../diamond/CAPACITY.md#simultaneous-uncertainty-without-knowing-the-means)
with $\tau=\log(5\cdot200\cdot12/0.01)$. The trace of
$R^THR$ vanishes. The block Frobenius norm bounds each
operator norm. With $g$ the gradient at the reading,
the two-sided radius is

$$
 \sqrt{2\tau}\|R^Tg\|+2\sqrt{\tau}\|R^THR\|_F+
 6\tau\max_i\|(R^THR)_i\|_F .
$$

The 176 individual histories and nine pooled sets fit within
200 sets and 12 comparisons per set. The 1% error allowance
is conditional on this family and detector. This is an
exploratory follow-up after seeing the pooled results. It
does not account for all prior decoder searches.

On [L2-824093](sample/spindle/records/L2-824093) home 0
receives the 487 active writes by local write 510 and
seals at 511. Home 319 does so at 508 and 509. The shared
active SHA-256 is
`1dcfb5d358ae45f333ce54e26b80c22396c9e722578c6d7b8f7242835d4b75f1`.
All 268 selected groups have one child. The transaction counts
are 127 quiet and 74 and 67 exposed. The corrected comparison
splits into 137 and 131 terms. Its interval is
$[0.00145,0.19934]$. On the ordinary comparison the interval
is $[-0.02348,0.12625]$.

The [second calculation](receiver.py) uses the same group
selection and radial calibration. It decodes the opposite
endpoint, checks all local assignments using the load rule
and forms the field norm directly in the real meter coordinates.
A QR factorization gives the quadratic error without the
projected covariance formula. The centre and conservative
radius agree within $4\times10^{-15}$. Using the largest absolute
eigenvalue per block tightens the radius to 0.08988 rounded up.
This checks the calculation on the same records.

**Scope.** This rules out a universal conversion in that joint
hypothesis at the stated resolution. It leaves open ordinary
geometry on this individual sphere, an alternative register,
a different source or radial calibration and the possibility
that the assumed change in preparation fails to preserve volume.
No price test supplies an independent area or proves the
Einstein equation on Spindle.
