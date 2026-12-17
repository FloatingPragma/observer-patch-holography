# Can a common detector lottery pass the nested test?

**Yes at six cuts. No at the next cut.** One lottery over 219 of the 640 recorded settings passes **all 588 inequalities** on the 98 preparations. It must mix interior and exterior reports. Adding only home 1112 at the seventh cut leaves six successful preparations for this lottery. Even retraining all the weights cannot make any lottery with a nonzero response pass all 98 at seven cuts. The [integer certificates](certificate.json) and [seventh-cut certificate](outer.json) make both conclusions independent of an optimizer's status.

## 2a · What is measured

The [plan](PLAN.md) uses the same two launch homes, tree, 98 field pairs, 32 local stops, five charge contrasts and two terminal detectors as [the propagation test](../propagation/README.md). Launch from 1113 or observer 0 (1118) and match $2n$ appointments of 1113 to $3n$ of 1118 on a fresh copy. Keep the detector setting $Z$ in the record together with the outcome $Y$ but do not reveal the arm $J$. At each fitted radius resolve the tag home on the selected side and pool the other side into one symbol. The setting lottery is independent of the arm, radius, mixture fraction and preparation. Its weights were found using all six cuts. The method is exploratory.

For $p=(d-1)/(2d-1)$, $m=(1-p)P_0+pP_1$ and $\Delta=P_1-P_0$, each setting gives $s_z=-\sum_i\Delta_i\log m_i$. The chain rule gives
$$
\frac{d}{dp}H(Z,Y)=\sum_z w_z s_z,
$$
since $H(Z)$ is fixed. Independent copies with a fresh arm lottery each give the same sum up to overall scale. Hiding $Z$, sharing a single hidden arm across multiple reports or postselecting on an outcome changes the problem.

These are v5 follow-ups on prepared copies. [Primary replay](../../loggate/calibration/sharp.py) checks the Level 202 opening, job `20261216-v5-r13952-02` shot 0, manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [receipt](verified.json) includes the field pairs, cuts, source digests and response table. No elapsed proper time is assigned to a list.

## 2b · Proof and scope

Use $R=(0.75,1.05,1.2,1.6,2.1,2.4)$ about 1113 and reserve $2.6$ for the next comparison. Put $F_i=R_i s_i$, $x_i=R_i^2$, $D_i=(F_i-F_{i-1})/(x_i-x_{i-1})$ and $G_i=D_i-D_{i-1}$ with $x_0=F_0=D_0=0$. In a common flat slice the conditional conformal law $F(x)=\pi\int(x-r^2)_+\,dE$ with $dE\ge0$ requires $G_i\ge0$. Conversely put masses $G_i/\pi$ at squared radii $x_{i-1}$ to reproduce every sampled $F_i$. This is an existence test for a radial measure per preparation.

Form a column per setting by stacking $G_i$ over all preparations. The [witness](witness.py) checks the following claims using 192-bit intervals on the terminal amplitudes, probabilities and logarithms.

* **Construction.** Each row of `mixed` gives launch home, charge contrast, interior flag, stop and integer weight in millionths. Interior reports receive 514,264 tickets. The smallest pooled increment exceeds $0.000354$. At 346 → 340, with 340 the archived field, the six entropy responses are approximately $(0.000270,0.000561,0.002942,0.010423,0.019113,0.024632)$. The seventh is $0.024017$, giving $G_7=-0.010733$.
* **Exclusions.** Let $A$ contain the relevant columns and $B$ the additional equality rows below. Each certificate gives integers $y\ge0,z$ with $y^\top A+z^\top B$ strictly negative on **every active column**. Any nonnegative weights with $Aw\ge0$, $Bw=0$ must put zero weight on every such column, by multiplication and summation. Of the 640 columns, 128 equal-charge settings vanish because the relative electric change is zero. The four $j=+3$ first-list settings vanish by the [unique-path detuning symmetry](../propagation/README.md). The remaining 508 columns are checked individually.

| Excluded for a common nonzero lottery | Equality rows $B$ | Active columns |
|---|---|---:|
| Interior only, six cuts | None | 254 |
| Exterior only, six cuts | None | 254 |
| Either side, support within $R_4$ | $G_6=0$ in each preparation | 508 |
| Either side, common total and support within $R_5$ | $D_6$ equal across preparations | 508 |
| Either side, seven cuts | None | 508 |

For support inside $R_4$, $D_5=D_6=\pi\int dE$. For support inside $R_5$, $D_6=\pi\int dE$. Thus no common conversion of the $1/2$ electric price increment to the entire source confined inside $R_5$ works, even when the spatial profile can vary.

A lottery mixing a refining interior and a coarsening exterior report is a joint comparison. It cannot be credited as a nested algebra of interior records on this evidence. The successful six-radius fit permits preparation-dependent inferred sources. Neither it nor the exclusions settle the physical regional entropy, calibrated geometry, independent stress or fixed-volume area in the [Einstein implication](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L175).

## Replay

From the RER root run

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.nesting.pool.witness
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam_v5/research/holography/common/nesting/pool
```

[`search.py`](search.py) is optional numerical discovery. The verifier needs only the certificates and pinned source inputs. The tests independently rebuild the field transfer matrices and the certificate products. In the receipt, `e12` numbers are rounded in units of $10^{-12}$. Strict signs are checked before rounding. The `y` entries use zero-based context-major row indices. The `z` entries are the signed multipliers for the indicated equality rows, using the first context as the common-total reference.
