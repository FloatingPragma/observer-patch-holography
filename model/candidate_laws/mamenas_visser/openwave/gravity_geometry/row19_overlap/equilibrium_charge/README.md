# A measured overlap source requires a smaller boundary on the stationary cell

On one prepared Mamenas–Visser cell, changing a single native pair comparison increases the regional modular energy and the entropy of the observers’ twelve-tag word. At the same enclosed clock volume, independently timed seams form a smaller boundary. The ordinary area price is fixed before the intervention. All twelve individual tag distributions remain exactly fair. This supplies a finite example in which observers see the geometric consequence of a source carried by joint records. [Ordinary equilibrium and strict ceiling](../../row26_stationarity/conditioned_equilibrium/README.md) · [Prospective source and controls](DESIGN.md)

| Held change at source setting \(a=-1/32\) | Independent measurement | Simultaneous 99% interval |
| --- | ---: | ---: |
| Modular energy from a randomly addressed SWAP comparison | +0.000879891 nats | [+0.000879224, +0.000880558] |
| Modular energy from the twelve-tag word | +0.000879811 nats | [+0.000879399, +0.000880222] |
| Entropy of that word | +0.000777049 nats | [+0.000775354, +0.000778743] |
| Area from the seam clocks | −0.000860314 tick² | [−0.000938225, −0.000782402] |
| Enclosed volume from the same clocks | −0.000000719 tick³ | [−0.000055452, +0.000054015] |

Both signed strengths and their half-strength repeats resolve the predicted modular and geometric signs. Turning off volume compensation at \(a=-1/32\) gives a measured volume change of −0.00324036 tick³. Replacing only the physical SWAP sign with an independent fair sign makes the signed effects consistent with zero in all four controls. [All thirteen banks and raw denominator counts](records.json.gz) · [Measurements, uncertainty and controls](results.json)

## How two observers create and measure the source

Keep the ordinary polarized ranging material and the six comparison vetoes of the certified stationary cell. Choose one pair uniformly within one of the two seam classes, giving each class equal chance. The source records its native SWAP sign on fresh isotropic copies of the committed tags. A randomizer whose retention probability depends on that sign determines admission. Strength \(a\) acts on the six same-axis seams; a second strength \(b\) acts on the 24 crossing seams. The reference clock and the condition of fixed enclosed volume determine \(b\). Neither the word entropy nor the area is consulted. At the reported setting \(b=0.03157725306\). About 22.68% of the original fair starts pass both gates. The full acquisition retains the two refusal counts as well. This is a reproducible conditional source. [Sampled native sign, preparation and independent clock banks](experiment.py)

Write \(X_e=t_it_j\) for a recorded pair, \(M=\sum_D X_e/6\) and \(C=\sum_{e\notin D}X_e/24\). On the ordinary source \(E_0 M=\rho=2/71,\ E_0 C=0\). The physical instrument gives \(P(AB+\mid X_e)=(7+X_e)/12\). Summing over the randomly chosen seam, its actual sign and the source coin gives the retained word law exactly:
\[
 p_{a,b}(t)=p_0(t)\{1+a(M(t)-\rho)+bC(t)\}.
\]
Simultaneous reversal of every tag preserves this law. Each one-port marginal is consequently fixed, even though joint correlations, including some higher even moments, can change. The complete fair-start, ordinary-veto and final-retention histograms identify which distribution the observers’ entropy describes. [Independent enumeration and review](../../row26_stationarity/equilibrium_review/REVIEW.md)

## Why the area sign follows

The reference modular observable is \(K_0=c-6\operatorname{atanh}(\rho)M\). Observers determine its coefficient independently from the ordinary material, then infer \(M\) either from a set of joint tag readings or from native AB signs. At the same calibrated volume the local ceiling gives
\[
 \eta(A_0-A)\ \ge\ \Delta S
       =\Delta\langle K_0\rangle-D(p_{a,b}\Vert p_0).
\]
Here the relative entropy costs approximately 0.00010276 nats. The source pays that cost and leaves a resolved positive entropy surplus. Keeping the old boundary area would exceed the ordinary ceiling. The independent area reading also verifies the finite inequality at each registered volume-matched amplitude. The local Hessian proof gives a neighborhood theorem; the individual finite comparisons test the actual amplitudes without needing a lower bound on the size of that neighborhood. [Finite contraction implication in Lean](../../row26_stationarity/ordinary_equilibrium/OrdinaryEquilibrium.lean) · [Certified ordinary ceiling](../../row26_stationarity/conditioned_equilibrium/PROOF.md)

All quoted intervals allow for counting variation. The modular intervals include the uncertainty of the independent ordinary pair coefficient. Plug-in word entropy is bounded by a simultaneous word-support test, Hoeffding concentration of the true surprisal and a finite-sample bound on empirical relative entropy. Clock intervals use stopped, independently ticked return times with a geometric tail. The replay encloses the continuous balancing setting by rational intervals, propagates the clock uncertainty to area and volume and carries the finite rounding error of the implemented setting. The large independent ensembles are sampled through exact count distributions. In addition, 65,536 complete original starts per arm run through the two explicit veto gates. [Confidence bounds and volume certificate](readouts.py)

The measurement establishes charge-to-area response on this ordinary material. Dark-matter-like attraction in gravity Theorem 6.1 uses ordinary-coupled stress, with its spatial distribution and pressure measured on the same proper balls. The waiting-time geometry and this pair observable still need those physical identifications and a controlled refinement. The transported pointer experiment uses separate material. [Gravity paper premises and theorem numbers](../../paper-theorems.json) · [Transported overlap and pointer work](../stress_balance/README.md)

Replay the inference here with Python 3.12 or later. The second command regenerates all acquisition banks using the RER environment.

~~~sh
python3 -B readouts.py
OPENBLAS_NUM_THREADS=1 ../../../../../../../.venv/bin/python -B experiment.py
~~~

