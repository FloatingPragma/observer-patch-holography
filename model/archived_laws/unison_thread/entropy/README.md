# Can the electric impulse pay the entropy cost?

**On both Thread settlements the immediate electric cost fails a
fixed-volume stationarity test.** Some choices change this cost even
though their local entropy slope is zero. For the choices with a
one-bit slope, no common price works. Adding a separate constant for
each edge and incoming load sum still leaves a resolved discrepancy.
The test concerns a proposed source for an area change. Neither the
area nor the proper volume has been surveyed here.

[Plan](PLAN.md) · [Reader](read.py) · [Measurements](results.json) ·
[Checks](test_read.py) · [What Thread changes](../README.md)

## 1 · Which bits remain open?

Read [L3-1503001](../phase/manifest.json) separately at receivers 0 and
1279. Their copies agree. Use central contacts on active labels 2–271,
leaving a following opening. The two receivers seal at 320 and 316.
For [L3-1513001](../confirm_view/manifest.json) use the
[export from 0](../window.py) of a complete settlement with 4,518
active writes, sealed there at 4,566. Its opening meters cover 22
labels, so the central contacts run from 2 through 21. The reference
interval is $\pi/(6\log 3)$ per active origin write. Comparing labels
uses the common preparation. Neither the contact order nor the seal
time defines a global clock.

Fix the history up to the opening and the incoming loads at an odd
contact. The two opening errors share a signal and have independent
equal Gaussian laws. Their difference therefore gives a fair choice
$s=+1$ when the lower home wins and $s=-1$ otherwise. The
[guided order](../../unison_shuttle/law.py) is already fixed.
Consider only these terminal configurations.

* **Last.** Neither home has another contact this write. Both local
  transaction records have probability $1/2$.
* **Child.** One home has exactly one more contact, also last at
  its partner. One central choice makes their entering loads equal.
  This quiet outcome has probability $1/2$. On the other, exposed,
  choice an odd sum allows either keeping both loads in place or
  exchanging them. These outcomes have probability $1/4$ each.

The child's partner has no earlier dependence on either choice.
All branches preserve the load histogram, including whether the
next opening occurs. Later guidance may differ. The probabilities
refer to this cut before learning any later stopping date. Extending
the [Spindle count](../../unison_spindle/conditional_entropy/INCIDENCE.md)
to a whole Thread path would need to account for the feedback from
the guiding meters.

For the Shannon entropy $S$ of these local transactions, transfer one
infinitesimal unit of probability from minus to plus. In Child use
the exposed outcome with no exchange and leave the probability of
the exchange fixed. Then

$$
S'=\log(p_-/p_+)=r\log 2,
$$

where $r=0$ on Last and $r=\pm1$ on Child according to which sign is
exposed. The quiet transaction has two completions by the child's
unreported choice and each exposed transaction has one. Thus the
mean log number of completions has slope $-S'$ at the fair reference,
the [finite stock identity](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2222).
This register forgets the analogue readings and hand signs.
The probability transfers are mathematical variations. Neither choice
was forced in a new experiment.

## 2a · What changes in the field meter?

The branches being compared differ by **one unit of gain on just the
central edge**. At the electric update the loop kick is common to both.
The exclusion of the first write keeps the comparison from changing
the opening links. The central electric means immediately after the
update are $\mu+1/2$ and $\mu-1/2$. Even if the actual child exchanged
loads, it changed another edge, so the same formula holds at the
central meter. The [action normalization](../../unison_loom/ACTION.md#work-and-stability)
assigns $E^2/12$ to its central component. The other components cancel.
The difference in electric kinetic cost on the two compared branches is

$$
K_+-K_-=\frac{(\mu+1/2)^2-(\mu-1/2)^2}{12}=\frac{\mu}{6}.
$$

No branch was simulated. On the actual branch take $Y$ to be the
average of the two opening readings of this edge one label later.
Then $x=Y-s/2$ measures $\mu$ with variance 3. The opening average
error is independent of the difference that selects the next winner.
For this *meter* inference condition on all opening differences,
initialization and guiding errors. These fix every contact, mean,
selection and stop. No selected average error enters those choices.
The $x$ errors are independent because each central (label, edge)
occurs just once, even where the groups share transactions. This
conditioning is solely for the meter errors, distinct from the fair
odds before each transaction.

As a control use all labels with a next opening. Project the measured
edge vector minus cumulative gains onto the space of incidence
gradients. In the [central balance](../../unison_loom/BALANCE.md) the
loop term drops out and the initial field is quiet. Divide the sum
of squares by 3. The predicted chi-square law has 1,279 degrees of
freedom per label.

| Delivery | Measured | Calibration interval | Omitting gains | Upper limit for omission |
|---|---:|---:|---:|---:|
| 1503001 | 346686.5 | 343833.7–349397.9 | 380908.6 | 349232.6 |
| 1513001 | 26718.8 | 26091.3–27640.2 | 28690.2 | 27593.6 |

Both controls behave as predicted. This is a check of the gradient
part. It cannot certify all detector errors. The test needs no
long-range numerical integration of a link forecast.

## 2b · What would an area have to do?

Assume each probability transfer is admitted at fixed proper volume,
the transaction entropy above gives the entire changing entropy, and
the mean area change at the same cut is $A'=-c(K_+-K_-)$ with one
nonzero $c$. The [stationarity theorem](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)
requires $S'+\eta A'=0$ at a saturated calibrated reference. Therefore

$$
\mu=\beta r,\qquad \beta=\frac{6\log 2}{\eta c}.
$$

On Last the predicted zero applies even with a different nonzero
coefficient on each opportunity. On Child fit any real $\beta$.
The final test allows both classes together a new common $\beta$
and arbitrary additive offsets $d_{e,k}$ in $\mu=\beta r+d_{e,k}$
for each edge $e$ and incoming sum $k=1,3$. This absorbs, for example,
time-independent differences in stock between the two endpoint
assignments. The fit allows 1,980 such constants on 1503001 and
1,069 on 1513001.

| Delivery | Test | Contacts | Residual df | Squared residual / 3 | Upper limit | Minimum RMS correction to cost |
|---|---|---:|---:|---:|---:|---:|
| 1503001 | Last | 2874 | 2874 | 3495.2 | 3118.3 | 0.1005 |
| 1503001 | Child | 3243 | 3242 | 3754.3 | 3501.1 | 0.0777 |
| 1503001 | Both with offsets | 6117 | 4136 | 4485.6 | 4427.9 | 0.0271 |
| 1513001 | Last | 868 | 868 | 1044.6 | 1004.9 | 0.0574 |
| 1513001 | Child | 879 | 878 | 1103.1 | 1015.7 | 0.0849 |
| 1513001 | Both with offsets | 1747 | 677 | 829.2 | 798.6 | 0.0352 |

The fitted Child slopes $\sum r x/n$ are −0.1281 and −0.1312,
with simultaneous detector intervals [−0.2298, −0.0264] and
[−0.3264, 0.0641]. These estimate the best linear projections.
Both sets of individual observations have excessive scatter about
their fitted lines.

Each sphere contributes two controls, three residual tests and one
slope interval, with $0.01/12$ per comparison. For residual projection
$P$ the statistic $\|Px\|^2/3$ has a noncentral chi-square law with
rank $P$ degrees of freedom and noncentrality $\lambda=\|P\mu\|^2/3$.
The last column re-expresses the same upper-tail tests after scoring.
Solve for the noncentrality giving upper-tail probability $0.01/12$
at the observed value, then round $\sqrt{\lambda/(12n)}$ down for
$n$ contacts. This bounds the root mean square of the missing cost
component in the stated action units. The confidence allowance applies
to this retrospective family under the declared instruments.

**Scope.** At least one of the stated identifications must change
within this error budget. Extra matter or apparatus work, magnetic
energy after drift, a different register or a different physical
volume could change the prediction. Equal load counts give no
proper-volume guarantee. A future test should weigh the additional
term on the same contacts and reserve an independent boundary survey.
This result supplies no measurement of physical area or gravity.

## Replay

From the repository root in the project environment, use the existing
deliveries only.

~~~sh
d=model/candidate_laws/unison_thread/entropy
python -m model.candidate_laws.unison_thread.entropy.read | cmp - "$d/results.json"
python -m pytest -q "$d"
~~~

The checks select the same contacts by walking from the higher
endpoint and counting local completions. They compare the offset
fit to direct least squares on a subset, verify the lower bounds
and perturb the meter in a selection control. The digested row
columns are active label, edge, entering sum, recorded sign and
entropy sign $r$, each a little-endian signed 32-bit integer.
