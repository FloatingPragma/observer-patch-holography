# Can a common payment make a different local price work?

**Even allowing the apparatus to pay a different common amount at each stop, no nonzero fixed combination of the 63 tested terms balances every launch.** The observations at counts 12 and 20 suffice. This extends the [ordinary conservation test](../row_13/work.md), which required zero change. The reason to allow a common payment comes from eight comparisons of stopped copies.

[New readings](prices.json) · [Calculation](prices.py) · [Checks](test_prices.py) · [Input price changes](../row_13/work.json) · [Two-input visibility test](receiver.md)

## Eight ways to compare the guide

Use the same [twelve observers, clock and preparations](receiver.md#a-test-on-the-same-preparations), release `20261203-electric-seams-v1`, Level 202, radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are follow-up simulations. Keep the companion mobile, all electric writes, no marks in flight and every attempt. Assume one common isometry including the external apparatus, with its input independent of the launch. Assume an additive energy at both endpoints. Allow a different external output at each stop.

Prepare two **independent** copies of the indicated input and compare the exchange sign of the complete twelve-holder guide alone. A mixed input uses a fresh independent draw on each copy. If q is the odd fraction, the purity of the reduced guide is 1−2q. At each stop registered v4 predicts the following ideal frequencies by unitarity.

| Input | Odd frequency |
|---|---:|
| Each of the six signed columns separately | 0 |
| Equal incoherent mixture of the six | 5/12 |
| Equal coherent sum, normalized | 0 |

For a pure joint input, purity one of the guide implies that each output factors as gᵢ ⊗ rᵢ. A mixed external input can be purified outside the detectors. The mixture purity is Σᵢⱼ |⟨gᵢ,gⱼ⟩|² / 36. The six diagonal terms already give 1/6. Thus the measured 1/6 forces orthogonal guide outputs. The coherent sum is pure on the guide only if all six receiver factors are proportional. Otherwise its expansion on the orthogonal gᵢ would require more than one independent receiver direction. An apparatus that records the column passes the first seven settings but gives 5/12 instead of zero on the last one.

Therefore the final receiver distribution is the same for **every normalized input in the span**. Conservation of the additive mean requires the change in guide energy to be independent of launch at that stop. This is a conditional exclusion with ideal purities. The frequencies are predicted by the coherent model. A physical test would need the specified apparatus. Imperfect purities alone cannot bound the work of an arbitrarily wide receiver.

## Remove all common work before testing the price

Take the 63 [electric, exchange and three-position readings](../row_13/work.md#test-all-weights-together), with their existing units. Their fixed real coefficients are w. Include every squared and signed electric link and the exchange with its electric update. Constants per stock drop out. Treat a common price change at each stop as completely free.

For each of the 63 columns use five basis differences relative to the first column launch. For each pair i < j also take two differences between **orthogonal** inputs

    (eᵢ + z eⱼ)/√2     and     (eᵢ − z eⱼ)/√2,    z = 1 or i.

Each difference of changes equals twice the plus reading minus the two basis readings by linearity in mixtures. Thus the [existing 36 launches](../row_13/reader.md) give 35 contrasts per stop. Each contrast kills any common payment. Stack both stops to form a 70 × 63 matrix B. A viable energy needs Bw = 0.

The [integer check](prices.py) proposes a left inverse A, rounded to units of 10⁻⁶. Using the original entries in units of 10⁻¹⁰, it verifies ‖I−AB‖∞ < .001 and the indicated upper bound C on ‖A‖∞ by integer row sums. If the 63 original mean changes each have absolute error at most 10⁻⁸, then the error on a contrast is at most 4 times that. The maximum change difference for at least one orthogonal pair across the two stops is at least

    (.999/C − 63 · 4 · 10⁻⁸) ‖w‖∞.

| Admitted terms | C | Guaranteed contrast divided by largest absolute coefficient |
|---|---:|---:|
| All 63 independent weights | 22,000 | > .0000428 |
| One common weight for the eleven squared electric terms, all 52 other weights free | 735 | > .00135 |
| One common squared electric weight and the eleven exchange weights only | 65 | > .0153 |

In the last two cases the summed electric column carries the errors of all eleven readings. Use coefficient 1 on it to keep the independently calibrated price. The bounds concern uncertainty on the **changes**. They are conditional on that accuracy, including simulation and measurement errors. At one stop alone there are only 35 independent trace-free differences, insufficient for the 63-term question.

## Replacing an ideal implication with a finite test

For any proposed w, select a witnessing pair from the table's calculation. Compare the two signs of **that pair** with the [three copy settings](receiver.md#a-finite-implication-for-any-apparatus). If each odd probability agrees with the ideal pattern (0,0,1/2) to .0001, a receiver with energy range W can take a difference of at most .02 W. The last row at unit electric coefficient already requires W > .765 in the stated units. This is a design for a bounded receiver. The [direct C-pair test](receiver.md#what-precision-is-sufficient) gives the stronger bound 13.71 for the actual first matching.

The proof permits arbitrary common work, including offsets depending on time. It leaves energies with additional terms, interaction energy still present at a stop, nonlocal sweep phases, imperfect coherence and work by an externally driven schedule open. It neither weighs a single member of the ten nor establishes binding.
