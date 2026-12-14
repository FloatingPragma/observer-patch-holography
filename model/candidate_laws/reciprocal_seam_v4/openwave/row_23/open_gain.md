# What changes when the last contact stays open?

**The measured transfer ratio turns near the charged beat. Two constant amplitudes predict the turn.** A single complex multiplier on the booked output fails even within one frequency bin.

[Terminal rates](open_gain.json) · [Replay](open_gain.py) · [Checks](test_open_gain.py) · [OW-23](README.md)

## 2a · Observer measurements

Use the [ten-holder preparation](../row_15/nine_meter.md) from 1557806147 through 1557806862, release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. This simulated follow-up keeps all writes, prices and waits, zero exterior and parked faces. Begin before A with the lowest stationary duration line P of the held guide, a lower on holder 9. Each holder counts four local records ABCD per sweep.

Supply an equal coherent choice of n from 0 to 984. Hold exchange 8 for 984−n sweeps and restore it for n sweeps, with **no intermediate read**. Recombine against the uniform controller with relative factors exp(iωn), ω=2πj/985. Choose this length to put j=−2 within .000004 radian per sweep of the independently measured −.012761 ± .00039 beat. For held multiplier λ and released sweep U this bright arm applies the mean of exp(iωn)(U/λ)ⁿ up to a common phase. Its first frequency null lies 2π/985 away. This finite filter has sidelobes. Keeping a release label instead makes every frequency equivalent.

After A,B of the last sweep require holder 9 to have no upper, retaining both alternatives. Count a bright arm and an upper there after C,D. Holder 8 also reports lower or colour. All frequencies use **original trials**. Compare the native C to [booking only its final exchange 8](../threshold_readout/matched_return.md). On fresh copies also compare those two schedules coherently with relative phases 1 and −i, counting the bright port. Coherent scheduling and phase alignment are supplied.

| j | Booked b | Native / booked |
|---:|---:|---:|
| 0 | .000038753 | .499950 |
| −1 | .000083399 | .499948 |
| −2 | .000432603 | .499941 |
| −4 | .000158529 | .499960 |
| +2 | .000028698 | .499934 |

## Predict the last transfer from two sharp comparisons

With 8 initially upper just before C, calibrate once for each possible non-upper companion j. In thirds the electric square on the end link goes from qⱼ² to zero. The local generator on the two orders is diag(qⱼ²/108,0)+g(I−swap), g=π/4. Relative to the paid full swap the transfer amplitude is

    βⱼ = i exp[−i(g+δ/2)] g sin(h)/h,   δ = −qⱼ²/108,   h² = g²+δ²/4.

The other gates on C commute and D touches neither endpoint. Thus for **any previous history** native output equals the booked output times β on each of two orthogonal reports at 8. The independently calibrated squared gains .499698076 and .499996272 predict every tagged rate and both interference ports with no calibration on the release bands. The turn follows from the changing mixture. Halving just this last exchange rate on positive colour at 7 drops all tagged ratios below .28.

For booked and native outputs X,Y let b=‖X‖², a=‖Y‖². Bright rates u,v give c=⟨X,Y⟩/b = [4(u+iv)−(1+i)(b+a)]/(2b). The minimum of ‖Y−zX‖²/b over complex z equals a/b−|c|². For booked lower fraction f it is f(1−f)|β₅−β₁|². It exceeds .00007 on all five settings. With absolute errors ≤10⁻¹¹ per tagged rate including rounding and matched controls, b>.000028 makes ratio error <.000002 and error on c <.000005 by the triangle inequality. Both the −2 to −4 increase and nonzero residual survive. These are precision requirements on simulated readings.

The held clock calibrates a preparation beat. Restoring the contact permits the companion charge to change. Neither an independently weighed lightest free charge nor intrinsic running follows.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$p.open_gain"
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_open_gain"
~~~
