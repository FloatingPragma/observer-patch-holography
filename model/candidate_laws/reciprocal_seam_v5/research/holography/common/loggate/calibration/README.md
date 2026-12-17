# An independent rate measurement and a sharp locality bound

**2a · Observer measurement.** Three homes predict the change of the logarithmic aperture at contact 11 from other signed contacts. Observer 0 alone has an independent incoming-load check in 70 of the 98 paired contexts.

**2b · Shared geometry.** On the [observer 0 rim](../../area/README.md) no sum of fixed local sharp readings on the primary histories can reproduce these 98 slopes. One additional joint reading across a parked link suffices to reproduce every slope. The weights in that construction are supplied. Neither it nor the rate identity measures proper area independently.

[Replay](sharp.py) · [Exact certificate](sharp.json) · [Tests](test_sharp.py) · [Gate comparison](../balance.py)

## Which observations are used

The [Level 202 manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) for job `20261216-v5-r13952-02`, shot 0, has SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [catalogue](../../../../../cloud/receipts/level202-r13952/catalogue/central.json) gives the first inputs and contacts of the [registered preparation](../../stationarity/ceiling.json). Add 1,597,150,000 to short home addresses. The archive supplies field 340. Other preparations here are matched copies conditioned on their signed fields, as in the [consensus comparison](../../consensus/PLAN.md). Their laws follow by exact finite enumeration of 1,536 sharp histories using equiprobable recorded outputs of each write. Integer weights in units of $1/16384$ agree with the native squared amplitudes to $10^{-14}$ and reproduce all 1,150 public histories after summing over private outcomes. There is no sampling error in the enumeration. A contact index identifies an appointment on a home record. No clock duration is inferred.

### Reading the rate away from contact 11

On the 208 fields with $E_4=3$, the input loads and charges to contact 5 at 785 and 1106 are $(2,-3),(1,-3)$. Two further homes 796 and 1118 hold $(2,-3)$. Contacts 5, 6 and 8 route the single to one of the four. At the following comparisons

| contact $k$ | home under test | other home |
|---|---:|---:|
| 7 | 785 | 787 |
| 9 | 1106 | 1107 |
| 10 | 1118 (observer 0) | 1119 |
| 11 | 796 | 790 |

exactly one tested home has incoming load one. Call its index $T$. Its partner is single and its field is zero. The other three comparisons have unequal loads and different charges. The replay checks, **including the later signed reports**, that conditional on any complete field $f$, $T$ is uniform over its zeros among the four indices. For $E_4=0$, 114 of the 224 fields admit a history violating the single-location condition.

Hold all other signed fields fixed and compare $x$ with $E_{11}=0$ and $y$ with $E_{11}=-3$. Put $J=1$ on $y$. Predict $d=4-\#\{k\in\{7,9,10\}: E_k\ne0\}$ before using contact 11 loads. For $d=1$ there is no partner $y$ in all 12 cases. The 98 pairs have counts $41,43,14$ at $d=2,3,4$. Exhausting subsets of up to three of the other fifteen signed contacts selects the unique minimum predictor $\{7,9,10\}$ in that class.

Eligibility $R$ at 11 means $T\ne11$ here. For any $k=7,9,10$ with $E_k=0$, observations on separate field-conditioned copies obey

$$
\frac{\Pr(T=k\mid y)}{\Pr(T=k\mid x)}
=\frac{d}{d-1}
=\frac{\Pr(R\mid y)}{\Pr(R\mid x)}.
$$

Thus the logarithmic change $L_d=\log(d/(d-1))$ has 55, 44 and 70 checks at these three homes respectively, including the pair containing field 340. These are alternative detectors with the same conditioning, so their errors need not be independent. If both estimated rates have absolute error at most $e<1/4$, their log ratio has error at most $2e/(1/4-e)$ by the mean value theorem. Selection for each field must preserve its conditional law.

### Sharp test of a sum of local contributions

For a fixed per-history reading $A$ write $D_i A=\mathbb E[A\mid x_i]-\mathbb E[A\mid y_i]$. Absorb any constant gain into $A$. Allow **arbitrary functions** of the entire local sharp history at each of the 15 homes, and arbitrary functions of the two endpoint histories together on each of the five active rim contacts 7, 11, 13, 14, 15. Sum those functions. Each endpoint even receives both incident input and output labels and the private collars for the bound. This enlarges the class beyond the public protocol. The scores cannot depend on the remote conditioning label.

Use the five triples $(x_i,y_i,c_i)$

$$
(132,124,6),\ (144,140,-6),\ (178,172,1),\ (192,184,-3),\ (204,200,2).
$$

Mix $x_i$ for positive coefficients and $y_i$ for negative coefficients with probabilities $|c_i|/18$. Swap each choice for a second mixture. The exact histogram comparison finds identical marginals on **all 20** allowed views. Consequently $\sum c_i D_i A=0$ for the entire class. The required slopes give $6L_4-9L_3+3L_2=3\log(256/243)$. The worst error is at least

$$
\epsilon=\log(256/243)/6=0.00868600019\ \text{nat}.
$$

This bound is attained by $(\log(8/9)-\epsilon)(1-J)+4\log(3/2)\mathbf1_{T=11}$ at contact 11. Its errors in increasing $d$ are $-\epsilon,+\epsilon,-\epsilon$. A common constant makes the reading nonnegative.

**Control at the parked primary pair 785–796.** A terminal single at 785 together with $J=1$ has probabilities $1/3$ and $5/18$ in the two mixtures. Contact 6 joins precisely these homes but is parked on this release tree. Compare the two records after both finish. With $Z=\mathbf1_{E_7=0}$ and $H=\mathbf1_{T=7}$, take

$$
W=\tfrac12(1-J)Z-3H+2HJ.
$$

Uniformity gives $D_iW=Z[1/2-3/d+1/(d-1)]=\mathbf1_{d=4}/12$. Thus adding this one joint view permits the exact slopes via

$$
A=[3\log(3/2)-2\log 2]\,(1-J)+6\log(4/3)\mathbf1_{T=11}+6\log(256/243)W.
$$

This is a designed score for **pair differences**. Outside the tested class are nonlinear estimates on repeated preparations, collective propagation and joint comparisons outside these views. It concerns mean assigned slopes, with no interchange of a logarithm and mixing.

### Proper area remains a distinct comparison

The [stationarity test](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L86) needs the independently calibrated area functional on the fixed-volume variations. [Crossing density](../../../../../../../../paper/tex_fragments/CROSSING_READ_AREA_LAW.tex#L22) assumes spatial cell volumes, mesh and calibrated reach. The [clock and ray route](../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L5264) would give $V=A\bar L/4$ on a smooth strictly convex nontrapping rest region under the prescribed inward geodesic flux. For fixed proper $V$, a common area gain would then require $4V\eta(1/\bar L_x-1/\bar L_y)=L_d$ on each pair. This supplies a held test if the geodesic sampling, length conversion, common gain and fixed proper volume are established independently. These hypotheses do not follow from sharp primary records or counted homes.

### Replay from RER

```sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.loggate.calibration
d=model/candidate_laws/reciprocal_seam_v5/research/holography/common/loggate/calibration
.venv/bin/python -B -Werror -m "$m.sharp"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true -p no:cacheprovider "$d"
```
