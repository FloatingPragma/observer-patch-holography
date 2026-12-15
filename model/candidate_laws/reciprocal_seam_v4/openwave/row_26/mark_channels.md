# Do occupied directions count the area?

**The guide pairs can report their angular participation and weigh the pulse on the same trials. The participation stays fixed when the required area slope is negative.** Even matching the entire angular occupancy record leaves two distinct energy readings.

[Independent checks](test_mark_channels.py) · [Two-write experiment](mark_dark.md) · [Pulse preparation](mark_limit.md) · [Raw results](mark_dark.json) · [Required regional response](shell_readout.md)

## 2a · Add one local answer

In each four-home block of the dark experiment ask for **3 at home 1 and 2 at home 2** after the second write. For example, on D1542…1545 these are D1543 and D1544. The incident 2 amplitudes x,y on the inner two homes give joint probability |x−y|²/16. A blocked launch scores zero. This follows by keeping only the middle component of the click amplitude, and the test independently propagates the complete four-site sector.

With the same fair choice of stagger, also choose fairly to probe E or D. Draw the path and stagger independently for every angular channel. Write J for the sum of B odd probability slopes over the two paths and b for the occupied-pair slope. For one angular channel with load ξ the events have probabilities

    occupied = ξ b/(1+ξ b),      coincidence = ξ j/(1+ξ b),       j=J/32.

The second event implies the first. Occupancy means a colour 2 anywhere on the untouched partner, or equivalently one on the tested path. The test never adds or removes a 2. The joint answer measures a positive exchange price without subtracting a large occupancy reading. If the angular weights wᵢ sum to one and ξᵢ=t wᵢ, the slope of the probability of **any** coincidence is j. The [contact limit](mark_dark.md) gives 64N j → M, hence 32N j → E on the centred pulse. Here N is sweeps per delay unit. The factor N amplifies absolute slope errors. The required two-write probes act on the whole angular menu.

## Count channels without their names

Keep all trials, including zero, one and two occupied channels with respective probabilities P₀,P₁,P₂. Conditional on either hidden sign the occupancy bits are independent. Their laws do not depend on that sign. Their odds are t b wᵢ. Consequently, for t>0,

    P₁/P₀=t b,       1−2P₂P₀/P₁²=Σ wᵢ²=1/K₂.

Thus even unnamed probes give the effective number K₂. This is the same inverse participation that enters the [independent-channel fourth moment](../row_28/current_field.md). With channel names, conditional on one occupied, the name distribution is exactly w. Requiring its coincidence as well leaves that distribution unchanged because the conditional success fraction is j/b. The formulas cost at least a second-order occupancy frequency near the blank. No fixed precision there is claimed.

On the same N=10240 clocks, multiply the narrow launch amplitude by √(b_wide/b_narrow)=1.0000727312 using **only** the separate occupancy calibration. Use the exact ratio for equality. The two launches now have identical joint probabilities of every channel occupancy pattern at every drive and stop, since each path conserves the count of 2. This holds for repeated passive total counts. It does not apply to where the mark is seen or to the joint two-colour answers.

| Preparation | Occupancy slope | Any coincidence slope | 32N j | E from signs |
|---|---:|---:|---:|---:|
| Wide | .14566442 | .000043078 | 14.11578 | 14.19861 |
| Matched narrow | .14566442 | .000085646 | 28.06438 | 28.38006 |

Absolute coincidence slope errors below .000021 separate these forecasts. On refinement the amplitude correction tends to one, while the two energies differ by a factor two. No geometry inferred solely from the identical count laws can predict both required shell responses with one positive area coefficient.

## 2b · A sign test and an independent control

For a ball enclosing either centred pulse let q=√(1−r²), 1/4≤r≤1/2. The [scalar entropy comparison](six_marks.md) gives

    r Y/(2π) = (1−q) E − q I,      I=P−M/4 ≤ 2(1/80)² E,

using the variance moment about 1/2. Thus Y>0. At a fixed proper volume, stationarity with η>0 requires a **decrease** of area. The guide experiment does not establish the identification of this register with that region or admission at fixed volume. It tests the proposed identification on those assumptions.

At fixed weights, using only channels reporting a coincidence instead of conditioning on occupancy cannot give this decrease either. Normalizing their mean counts, or keeping the name on exactly one coincidence, gives respective laws

    rᵢ(t) ∝ wᵢ/(1+t c wᵢ),       c=b or b−j ≥ 0.

The second formula uses the odds of a coincidence. As t grows the ratio of new to old normalized weights decreases with wᵢ. The rankings stay fixed, so every top-k probability sum weakly decreases. Shannon entropy and inverse participation can only increase. With a uniform menu both are exactly constant. This rules out a positive area gain from either measure under the stated readouts, including arbitrary fixed offsets. It says nothing against a different independently calibrated ruler.

**What a change of menu would require.** Split each of K directions into two independent pairs of paths of weights (1±d)/(2K). Supply a modified illumination d=d₀+c t with 0<d₀<1. The inferred K₂=2K/(1+d²) now has log slope −2d₀c/(1+d₀²), of either sign. At fixed finite menu the entire sign-averaged preparation still has the same first derivative as for c=0. Indeed the odd powers of √t cancel, and changes in the weights inside the order-t term enter only at order t². The apparent change comes from a ratio at vanishing occupation. It does not prove a change of physical channel count. This is a changed preparation control, with both alternatives using the same v4 turns.

A practical independent check is to apply a **fixed nonzero calibration dose** on fresh copies to the putative responding menu. Repeat the three count frequencies. A reweighting confined to the source launch disappears, while a shared change of the weights would be measurable even at first order, provided the calibration launch samples those same weights. Its transfer to proper area still needs a ruler and fixed-volume comparison. Counting supplied angular channels by itself does not supply them.

Run `.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_26.test_mark_channels` from the repository root.
