# A binary comparison on a compact radial pulse

**The click slopes agree to within .03% across six settings. The area differences required for stationarity vary by more than a factor of four.** The difference is between two conditional means on the blank, where the rarest click has probability only 6.47 × 10⁻¹⁰. A binary outcome does not fix a one-bit area cost.

[Forecasts](pulse_click.json) · [Calculation](pulse_click.py) · [Checks](test_pulse_click.py) · [Pulse preparation](compact_current.md) · [Coherent detector](matched_count.md)

## 2a · C's reading

Reuse the compact pulse on the prepared colour guides, m★=1/2. Holders 10…13 on each short path compare signs through four sweeps, two continuing records per sweep. The contacts calibrate the linear drive. The following detector requires the effective scalar, the clock and coherent access to its modes. It has no measured click rates on the finite guides.

C uses the central line T=m−m★. With the supplied unit de Sitter interpretation take a stationary cap of areal radius a, q=√(1−a²), and flat clock interval d±S where S=a m★/q and d=m★/q−m★. D independently reads the [initial velocity variance](compact_current.md#2a--one-preparation-two-readouts). For b=1/80 or 1/160 the field at C per signed amplitude is

    h(T)=T b⁻² exp[1−1/(1−T²/b²)]   for |T|<b,   zero outside.

Each drive uses ±√t with equal probabilities and the sign unreported. Compare every trial to the blank. For each of the six choices set the filter from that pulse and interval before comparing. Different widths use different detectors. With s=2 atanh((T−d)/S), f=dT/ds and x>0 define

    B(x)=∫h(T) exp(ixs) dT,      v=B/√x,      β=2πx,
    A=∫β|v|² dx,      D=∫β²|v|² dx,      u=βv/√D.

Here D in formulas denotes a normalization. Collect the single mode u preserving relative phases. The blank mean is N=∫ |u|²/(exp β−1) dx. Click on any nonzero occupation. The displacement power is t|⟨u,v⟩|²=t A²/D. Either sign gives the same thermal reading,

    p(t) = 1 − exp[−t A²/(D(1+N))]/(1+N),
    p(0) = N/(1+N),           p′(0) = A²/[D(1+N)²].

The pulse entropy slope is A=2π²∫ f h² dT by Parseval and the [regional identity](compact_current.md). The bit's entropy slope is only −log(N) p′(0). Across these settings the latter is 1.746…2.401, while the regional slope is 11.306…47.815.

## 2b · What to check independently

Let Z be η times an independently surveyed area at fixed proper volume. Write Δ for E[Z|no click]−E[Z|click] **on the blank**. Require that the conditional means have no first-order change within either answer. Then Z′=−p′Δ, so stationarity predicts Δ=A/p′=D(1+N)²/A. The conditional restriction is an extra assumption. Check it on the driven trials and control measurement disturbance. Choosing Z from this formula would build in the result.

| Width | a | Blank click | Click slope | Required Δ in nats |
|---|---:|---:|---:|---:|
| wide | 1/4 | 2.0594 × 10⁻⁷ | .113423 | 99.68254 |
| wide | 3/8 | 3.7270 × 10⁻⁸ | .113430 | 152.93286 |
| wide | 1/2 | 1.0358 × 10⁻⁸ | .113433 | 210.67806 |
| narrow | 1/4 | 1.2824 × 10⁻⁸ | .113446 | 199.69480 |
| narrow | 3/8 | 2.3259 × 10⁻⁹ | .113448 | 306.05522 |
| narrow | 1/2 | 6.4690 × 10⁻¹⁰ | .113449 | 421.46433 |

At the last setting even one expected blank click takes about 1.55 billion independent trials. Errors e and δ on Δ and p′ respectively cost at most |p′|e+|Δ|δ+eδ on their product. Any changes within answers, clock and profile errors need separate bounds. No inferred area or measured mass follows here.

**Phase control.** Reverse the mode's sign above x=3 f(0)/b where f(0) is evaluated at T=0. This keeps the blank fixed. If the fraction of ∫|B|² below that threshold is r, the slope retains only (2r−1)², below .00075 in all six panels. Thus a blank rate check alone is insufficient.

## Why the full-band limit exists

F(s)=f h is smooth and compactly supported strictly inside the diamond. Its transform B falls faster than any power by repeated integration by parts and B(0)=0 by oddness of h. Thus truncating x to [ε,X] and projecting onto successively finer step modes converges first on that band and then on the full positive axis in the norm weighted by 1+2/(exp β−1). Both the displacement overlap and the blank converge. No infinite reference count is subtracted.

For the all-frequency normalization use

    D/(4π²) = ½ ∫∫ [(F(s)−F(y))/(s−y)]² ds dy.

Apply Parseval to each finite translation and use ∫ℝ (1−cos xt)/t² dt=π|x|. The script integrates the exterior of the support analytically, retaining both tails. The thermal integral above x=16 costs less than D/(exp(32π)−1) in DN. The numerical checks repeat the time quadrature with 144 and 224 nodes. Direct frequency integration to 256 f(0)/b agrees with A,D within 3 × 10⁻¹² relative. An independent Taylor expansion of the thermal kernel checks DN. These are convergence checks on the supplied profiles, without a finite-guide implementation or statistical precision claim.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.pulse_click"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pulse_click"
~~~
