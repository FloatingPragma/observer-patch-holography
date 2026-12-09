# Which generator did the pair clock follow?

Owners 1 and 66 read the two ends of strict birth 0, service rank 12, on the complete Level 2 sphere of seed 2026120113. On 38 moving cohorts their readings distinguish all six enrolled generator coefficients and locate the clock phase modulo a turn. Four zero-exposure controls leave the coefficient unresolved. The readings are outcome probabilities of the commissioned Collider instrument on matched preparations. Each query retains both outcomes and the refusal branch. [Earlier reference-clock experiment](../../experiments/reference_clock/README.md) · [Measurements](observations.json) · [Reconstruction](reconstruction.json)

## What the observer can infer

The initial word is $w_0$. The owner asks whether the link retained its prepared value (projector $P$) and whether the pair is a singlet (projector $E$). Write $D=p_P(0)-p_P(t)$ and $B=p_E(t)-p_E(0)$. For the family $H=E+\lambda P$, conservation of the expectation of $H$ gives $B=\lambda D$. A resolved displacement therefore identifies $\lambda=B/D$ without the link setting, exposure or rate. At an exact return to the initial word, every coefficient gives the same readings. For measured changes $b,d$ with allowances $e_B,e_D$ and $d>e_D$,

$$
 |\lambda-b/d|\leq \frac{e_B+|b/d|e_D}{d-e_D}.
$$

The receiver takes all endpoint quotients of its probability intervals. The same absolute allowance 0.0002 per query covers the pulse compiler and numerical errors in all 42 panels. It carries no information about the hidden setting. A short booked exposure also gives a design margin. With $\omega=\sqrt{1+\lambda^2}$, the two-word dynamics give $D=\sin^2(\omega t/2)/\omega^2\geq(t/\pi)^2$ for $0\leq\omega t\leq\pi$. At $t=\pi/3$ the guaranteed drop is at least $1/9$ throughout $|\lambda|\leq\sqrt{8}$. The six acquired short-exposure panels have lower bounds of at least 0.20141. These exposures belong to the controller. [Lean derivation and finite-error theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ClockGeneratorReadout.lean)

The third query applies the commissioned analyzer angle $-\pi/2$ before reading the singlet, with probability $p_Y$. For the clock angle $\phi=\omega t$, the two observable relations are

$$
 \cos\phi=1-2(1+\lambda^2)D,\qquad \sin\phi=\omega(1-2p_Y).
$$

The decoder intersects the cosine interval with $[-1,1]$ and uses the sign of the third reading to choose the allowed arcs. If its sign is unresolved, both arcs enter the result. A separate unit-sphere check can reject incompatible query triples. One pure terminal state alone leaves open which operation prepared it. The across-exposure forecast below tests the generator on a second preparation. [Decoder](decoder.py) · [Independent spectral tests](test_decoder.py)

## Withhold the singlet reading

Bernhard's 20 archived panels give the calibration cohorts. Another 22 panels use the same birth and Collider runtime. Twelve cross two booked exposures with three link settings at each end, four compare distinct generators at zero exposure, and six test the analyzer sign and a full additional turn. The decoder sees only the initial and final queries. The [setting key](scoring.json) supplies the controller settings when scoring the result. The widest coefficient interval spans 0.022813 and the widest angular set spans 0.007406 turns.

For each of the twelve crossed panels, take the coefficient interval inferred at $\pi/2$ on the same marked owner, link preparation and coupling. Withhold the terminal singlet and quadrature readings. The two flux readings and the initial singlet predict the terminal singlet as $p_E(0)+\lambda D$. All twelve measured probability bands fit inside their forecasts with at least 0.00040988 to the nearest edge. The two owners give the same six numerical comparisons when the link sign is reversed. At owner 1, for example, one forecast is 0.05503 to 0.05800 and the withheld probability is 0.05651 (rounded). The ideal reference generator with $\lambda=-1/2$ conserves its witness under every reparameterization. Its predicted band misses the measured band on all eight shifted panels, separated by at least 0.20131 in probability. All four reference panels agree. For the 512-step compiled circuits the allowance applies at the enrolled exposures. [Forecasts and individual allowances](reconstruction.json) · [Native acquisition](acquire.mjs)

At zero coupling, the exposures $\pi/3$ and $5\pi/3$ give the same flux and singlet probabilities at each owner. Their third readings are 0.06699 and 0.93301. At $7\pi/3$ all three readings agree with $\pi/3$ within allowance. The owners can distinguish these two senses of phase advance while the number of completed turns is unobservable. A common rescaling of the generator and inverse rescaling of the exposure also preserve the readings. The comparison identifies a generator ratio within the commissioned two-word family. Row 27 requires a source-dependent metric effect on an independently calibrated clock or optical signal. This experiment supplies a test that can exclude a clock-rate interpretation of a source setting.

## Replay

From the OPH root, run the reader without arguments to decode the observations alone. Use `--forecast` to print the twelve predictions and their calibration IDs. The forecasting path uses the marked endpoint, link setting and coupling to match visits and works with every quadrature and the target singlet columns removed. Verification then compares the forecasts with the withheld readings.

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.clock_reconstruction.experiment --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_27/clock_reconstruction
```

In the experiment directory, `python -B check_circuit.py /path/to/large-defect-collider` uses mpmath at 50 digits to reconstruct the 66 terminal queries in the 22 additional panels. The largest discrepancy from the compiled circuit is below `1.47e-13`; against continuous evolution it is below `1.30e-6`. The held link values, 512-step compiler and analyzer all enter this independent calculation. [Circuit check](check_circuit.py) · [Bound Level 2 manifest](level2-manifest.json)

The electric release is `20261203-electric-seams-v1`, with Level 2 manifest SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`. The source panel file in the pinned Collider has SHA-256 `307a577472c0e18de5e23de912d9d2f442d096e68a112c22494699a1e8ed54a2`. From this directory use `node acquire.mjs /path/to/large-defect-collider --verify` to reacquire the crossed runs and the controls and verify the archived input hashes. [Collider revision](https://github.com/muellerberndt/large-defect-collider/tree/2797d7aa87c66a8d0daf24219ffc6118add5ea14/science/reference_clock) · [Release manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level2/manifest.json) · [Fresh branch weights](fresh-branches.json)
