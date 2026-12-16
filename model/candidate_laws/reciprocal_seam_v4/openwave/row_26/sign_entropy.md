# A measured entropy law for the neutral source

**For a steady exchange change with matched exteriors, each holder’s entropy slope equals its exchange slope times ln(7/3).** The entropy here belongs to separate exchange sign records. For a moving variation through the same reference the slope measures exchange minus pressure. Adding two return rates separates them.

[Measurements](sign_entropy.json) · [Calculation](sign_entropy.py) · [Checks](test_sign_entropy.py) · [Lean proof](SignEntropy.lean) · [Charged return](visitor_echo.md)

## 2a · What the holder records

Use the [registered neutral guide](visitor_echo.md) on Level 202 r13952, release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Start before B=(23,45). Stop then or one continuing record later before A=(12,34,56). Use separate fresh copies to read the odd sign on each incident link at the chosen stop, including inactive links via the supplied terminal analyser. No earlier reading selects a trial. These are simulated follow-ups. A single trial supplies a sign. Repeats give the probability.

For each sign let p be its odd probability and h(p) its binary entropy in nats. Six of the twenty orthogonal neutral directions are odd on any chosen link. The uniform reference therefore gives p₀=3/10. Its measured surprisal difference is L=ln(7/3). Keep the entropy of the independent records at a site, Sⱼ=Σ h(p), summing over its incident links. A terminal site has only one link.

The [two balance laws](../row_23/neutral_stress.md) give qⱼ−Hⱼ=Σ p for exchange q and longitudinal pressure H. The [local blank condition](../row_23/neutral_response.md) fixes their form within the tested class after one calibration. On any differentiable variation through the uniform reference,

    S′ⱼ = L(q′ⱼ−H′ⱼ),      Sⱼ−Sⱼ₀ ≤ L Δ(qⱼ−Hⱼ).

The inequality compares a finite change to the reference. The slope follows by differentiating h. Lean checks both statements including the bound at p=0,1. The calculation checks the incident operator and the physical input rates. The mean change of the reference surprisal is exactly LΔ(qⱼ−Hⱼ) even at finite amplitude.

**Steady controls.** The [four matched changes](regional_null.md) span the tested differences. The pressure change is zero at both cuts. Divide the site slopes by LC, where C=1/2048.

| Change | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| F | 0 | 0 | 1 | 1 | 0 | 0 |
| R | 0 | 1/2 | 1/2 | 1/2 | 1/2 | 0 |
| N and V separately | 0 | 0 | 0 | 0 | 0 | 0 |

Count each link once over the guide and the slope is L ΔQ/2. For symmetric high and low runs with sign probability difference d of magnitude at most C, the error of replacing the entropy difference by Ld is at most |d|³/2 per sign. The third derivative of h has magnitude below 12 over [.29,.31]. For measured rates in that interval add one absolute rate error per rate, since |h′|<1 there.

## A moving control with identical sign entropies

At entry 1235, site 3, prepare the inverse B image of (004044 ± i 000444)/√2. Compare at the A cut. The unprobed odd rates on 23 and 34 are 1/4 and 1/2 on both arms. On separate copies the charged neighbour 1370899760 compares its [second returns](visitor_echo.md) at write four. On this cut those rates recover W=3q/2−H. With P the sum of the two sign probabilities, or equivalently with ΔP equal to the change in summed mean reference surprisal divided by L,

    q = 2(W−P),       H = 2W−3P.

| Phase | +1 home | −3 home | q | H |
|---|---:|---:|---:|---:|
| −i | .187551 | .191615 | 1.5 | .75 |
| +i | .191023 | .222559 | .5 | −.25 |

The return calibration costs less than 31ε on W for absolute rate errors ε. Including both sign errors gives at most 66ε on q and 68ε on H with exact gains. Both contrasts survive ε=.003. The calculation checks the inversion on every launch matrix element. The activity and pressure use guide units.

## 2b · Which implication survives?

The independent signs give a measured entropy calibration for the **source**. On **one** copy at holder 2, read 23 before B and 12 one write later. The blank joint probabilities are (19,9,9,3)/40. On F the first reading changes the second contrast from zero to −5C. The joint entropy slope becomes −5C ln(19/9) while the fresh slopes and Δq₂ vanish.

Even simultaneous signs can be correlated. For example the full three-sign A record has ranks 7,3,3,1,3,1,1,1 in binary order. On the complement U each joint probability changes by (−1) to the number of odd outcomes, so the joint entropy slope is ln(27/7) while every separate sign slope is zero. Adding one log dimension per joint outcome would require 7d₀₀₁d₀₁₀d₁₀₀=27d₀₀₀ to kill U. With each dimension bounded by its bin rank this forces the full ranks and a constant A score. B alone then misses F once its hidden double-odd response is removed. [Counts alone](edge_counts.md) have a related obstruction.

The [finite entropy theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L114-L136) still requires a physical regional algebra with its bulk and edge terms. The entropy of independent copies does not establish that premise. Neither a proper-volume reading nor an area slope was used in the source calibration. Those must come from an independent reconstruction for OW-26 and OW-27.

From RER run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.sign_entropy`. From `Lean` run `lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/SignEntropy.lean`.
