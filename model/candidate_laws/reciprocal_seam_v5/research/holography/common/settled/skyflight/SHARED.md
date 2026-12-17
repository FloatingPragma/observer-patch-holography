# One running clock and two return times

**2a · Same signal, same clock.** On a single unlabelled train of neutral releases, D can read the two mean intervals between detections. In central interval units they are $e^{-y}$ and $e^y$ with $y=\operatorname{atanh}r$. Their half-log ratio gives the optical length. Their half-difference gives **$\sinh y$**. These are long-run readings, with a finite endpoint check.

**2b · Consequence.** A single stationary clock with the measured lapse cannot make the mean interval difference proportional to radial optical length on these openings. It measures the proposed *optical areal radius* instead. In the static interpretation, the measured sky metric divided by lapse squared becomes $dy^2+\sinh^2 y\,d\Omega^2$ up to common scale. Neither this interpretation nor identification with physical light is forced.

[Protocol](shared.py) · [Observed intervals](shared.json) · [Checks](test_shared.py) · [Lean algebra](Shared.lean)

## One receiver

Use the [same six registered homes and manifest](README.md#a-pulse-the-receiver-can-follow) of Level 202 v5 fork 204. These are fresh experiments continuing the archived D outcome. D always sends the same neutral back to A. Use the [polar analyzer](../sky/sky.py) and search **all six ports** by complete transfers to D. A hit in D,B,C gives plus. The other three give minus. Exactly one is found per cycle. Reverse the order as a control. Neither a polarity tag nor a timeout is assigned at launch.

From that D hit take a sharp DB comparison. This supplies a second, independent fair sign. Restore D on a B outcome. Use both signs in the [running paired clock](../skytime/README.md), writing on longitudinal disagreement or a return to equal transverse tallies. The clock continues across deliveries with no sign-selected resets. It needs no r, elapsed schedule time or second stock. Start with an empty tally. The finite-start transient does not affect the rate. Date both streams on this very same record, keeping consecutive hits on an unchanged date.

## A general timing constraint

Write $p_\pm=(1\pm r)/2$. Let C be any nondecreasing receiver clock with positive limiting ticks per cycle v. In n cycles let a port have k deliveries, first at clock reading F and last at G. Its $k-1$ completed gaps sum to $G-F$ exactly, including all zeros. The receipt reports both endpoint remainders. For positive limiting frequency p the last delivery index divided by n tends to one, so the endpoint terms divided by n vanish. The mean gap is therefore **v/p**. This argument allows dependence of ticks on the returns and arbitrary memory. It also holds in expectation for a separately running stationary clock independent of the trials, timing through the first hit from a fresh start, by summing the mean ticks over surviving attempts.

Here $v_0=1/(2\sqrt2)$ at the centre and $v/v_0=\sqrt{1-r^2}$ by the paired clock theorem. Divide each mean gap by $2v_0$ to get a,b. Direct substitution gives
$$
 a=e^{-y},\qquad b=e^y,\qquad
 ab=1,\quad (b-a)/2=\sinh y,\quad (a+b)/2=\cosh y.
$$
[Lean](Shared.lean) checks the balance identities. The log ratio alone only recovers the relative port frequencies. Even a unit counter gives the same log ratio. The product and difference test the shared clock.

For the difference to give y with one fixed gain, the clock would require $v/v_0=(1-r^2)y/r$ by calibration at the origin. This conflicts with the measured lapse at every positive r. More generally $\sinh y/y$ increases strictly for $y>0$, since the numerator of its derivative has derivative $y\sinh y>0$ and vanishes at zero. Once the zero offset is fixed, even an arbitrary gain incurs at least **10.567%** maximum relative error on the two held settings. For ratios A and B at the nearer and farther settings the bound is $(B-A)/(B+A)$, attained at gain $2/(A+B)$.

| Word | Lapse measured | Half-log ratio | Half-difference | Predicted $\sinh y$ | Difference scaled to y at 01, exact | Target y |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 1.00323 | .00137 | .00138 | 0 | 0 | 0 |
| 01 | .66286 | .97298 | 1.13640 | 1.13389 | .97296 | .97296 |
| 0101001 | .80297 | .68483 | .73871 | .73790 | .63317 | .68344 |
| 0001011 | .48746 | 1.35225 | 1.81333 | 1.80739 | 1.55086 | 1.35403 |

The simulated banks have $2^{19}$ launches per word with seed 202612171216. The exclusion uses exact limiting rates. At these settings the [finite variance bound](../skytime/README.md) gives standard deviation below .0025 in normalized clock rate, and the sign frequencies have binomial standard deviation below .00070. No independence of the two measurements is used.

The [first-delivery protocol](README.md) instead restarts the record-high comparison at each emission. It can give a mean log delay precisely because it changes the clock rule. This constraint concerns repeated polar receptions. A source-dependent propagation time between separate emit and receive events would require its own timing comparison.

## Replay from RER

```sh
d=model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skyflight
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skyflight.shared
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Shared.lean")
```
