# An equal-price exchange and the work reference it misses

**Two charged cells exchange a high and a low answer on .076386 of all attempts with exactly equal endpoint totals.** The same release also gives a second interference signal. To reproduce both signals while conserving additive active price, a supplier must start with a price standard deviation above **.58 radians per count** and with coherence between different prices. The conclusion uses no particular supplier design.

[Calculated readings](price_swap.json) · [Replay](price_swap.py) · [Independent prediction](test_price_swap.py) · [Switch control](action_bank.md)

## 2a · Two readouts on the released pair

Use the [two-lower Level 4 guide](pair_kick.md) with bias b=0 or 1, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep its compensators and all electric writes. A acts within cells, B between them. Each holder counts continuing records including waits from the aligned release before A. These are simulated follow-ups. Supply the preparation, local phase axes and calibrated terminal detectors.

In each central cell (3028,3031) and (3030,2985), order the one-lower positions left then right. The [sharp charge and odd comparisons](pair_kick.md#2a--two-counts-of-the-same-release) independently determine each rightward electric increment d from transfer probability p and odd probability u as g(1−2u)/p. Use the registered short exchange g=π/4 and common increments by rank along the guide. They give d₁=(3+2b)/36 and d₂=(−3+2b)/36. Within these two cells the A price is additive up to a constant. Its two local lines L,H in increasing order diagonalize

    [ 0   −g ]
    [−g    d ],     gap Ω = √(4g²+d²).

Choose the first component of each real eigenvector positive. Prepare HL and release for AB or ABA with no intermediate measurements. At each stop on fresh trials ask the line in both cells, or measure their Pauli signs in the ordered L,H bases with X interchanging L,H and Y taking L to iH. Every setting checks local one-lower occupancy. Give misses zero in all rates and sign products. The four joint rates and four product means include every attempt. On a tree the fixed outside writes in this occupancy block permit these local comparisons, with the internal link write included.

Define z and h by the reported means

    4z = XX+YY + i(XY−YX),        4h = XX−YY − i(XY+YX).

They are the LH,HL and LL,HH off-diagonals respectively. The next A alone predicts z₃/z₂=exp[i(Ω₁−Ω₂)] and h₃/h₂=exp[i(Ω₁+Ω₂)]. The gap differences and sums are independently calibrated. The count comparison only sees them modulo a turn.

| b | LH rate | A price change on LH | All-attempt mean change | Im z₂ | Re h₂ | Re h₃ |
|---|---:|---:|---:|---:|---:|---:|
| 0 | .076386 | 0 | −.198644 | −.128069 | −.068766 | +.068765 |
| 1 | .076164 | −.005883 | −.176149 | −.127625 | −.073515 | +.073498 |

At b=0 one cell loses 1.57300526 and the other gains exactly that much on LH, by opposite detunings. At b=1 the reversal has nearly the same rate but a different price. The change in Re z from two to three counts goes from zero to +.0007513. The signed change in the table is final minus initial material price. Use [separate electric and exchange means](../../SPEC.md#switching-contacts) on fresh trials for the all-attempt change. No work value is assigned to individual interfering paths.

**Independent forecast.** Among outcomes returning one lower to each cell, B can only leave both in place. A hop out or across cannot be undone in that visit. For a facing unequal pair with hop increment e the stay factor after removing the original electric phase is

    R(e)=exp[−i(g+e/2)] [cos t+i e sin(t)/(2t)],   t=√(g²+e²/4).

For position bits i,j starting at zero, multiply the HL amplitude by exp[−i(i d₁+j d₂)] and the outer factors R(−d₁) if i=0 and R(d₂) if j=1. Include the middle factor R(−d₂) for 00 or R(d₁) for 11, unity otherwise. Rotating back predicts all four rates and both complex readings against all 66 placements. Suppressing only the middle exchange while retaining its electric wait drops the b=0 LH rate to .011527. Independent flips can thus imitate a reversal.

For separable cell outputs, including mixtures and local occupancy filters, 2|Im z| ≤ 2√(p_LL p_HH) ≤ p_LL+p_HH by positivity on each product and Cauchy–Schwarz. At b=0 the left side exceeds the last bound by **.117747**. The disconnected control obeys it. This excludes separate drives with only shared classical randomness for this input and these calibrated local analyses.

## 1 · What must a conserving switch supply?

Assume the switch protocol from A through B back to A conserves the full additive endpoint price as an operator, including all suppliers and clocks. Assume no endpoint interaction energy and that the detector reads the material alone. The material starts on an A eigenline. An initially price-diagonal supplier therefore gives a reduced output commuting with A. At zero bias z can survive, h cannot. At bias one both must vanish. The [sharp whole-price bank](action_bank.md) realizes exactly these losses while preserving all four line rates. Its intermediate shifts cancel and the final ladder distinguishes unequal total prices. In particular on the zero-bias LH outcome the bank returns to its starting levels. Recording the two local prices separately can erase z even here.

For a general supplier, its initial variance is the total initial variance, hence also the final total variance. For each pair of lines i,j use a Hermitian off-diagonal unit exchange between them, with phase chosen to maximize its mean commutator with the total price. That commutator has magnitude 2|Δ c| for gap Δ and coherence c. The observable squares to the projector on the pair, with mean q. A real linear combination of the two exchanges has second moment equal to the sum of their second moments weighted by the squared coefficients, since the pairs are disjoint. Applying the variance inequality for a commutator and taking coefficients |Δ c|/q with aligned signs gives

    Var(supplier) ≥ (Ω₁−Ω₂)² |z|²/(p_LH+p_HL)
                  + (Ω₁+Ω₂)² |h|²/(p_LL+p_HH).

The square roots are .58154 and .59886. Even replacing the two differences of endpoint prices by any lifts of their measured phases gives floors .57990 and .59643, provided the four lines remain price eigenvectors and the prepared input sharp. A common price per stock always cancels.

There is a weaker check even for generators mixing degenerate phase lines. Require a sharp input and that the next A implement one unit of that same generator. The sum of the two phase-aligned Hermitian exchanges has norm one. Its expectation changes by 2(|z₃−z₂|+|h₃−h₂|) with phases chosen for the changes. Under the material generator plus the independent supplier generator the absolute derivative is at most twice the conserved total standard deviation. Integrating over one unit gives a floor **above .137** for either launch. The interpolation here is a mathematical bound on the proposed generator.

**Resolution and scope.** With exact calibration and absolute errors ε per rate or sign mean, each coherence costs at most ε/√2. At ε=.001 both registered spread bounds remain above .57 after lowering the magnitudes and adding 2ε to each denominator. Resolving the smaller Re z change takes finer accuracy, for example ε=.0001. No sample size is claimed. These bounds concern an exact conserving implementation of the recorded release with the stated energy assignment. An externally driven schedule can instead supply the phase reference. The experiment neither measures that external store nor determines the price of an added stock, an absolute rest mass, gravitational stress or running of a coupling.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$m.price_swap"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_price_swap"
~~~
