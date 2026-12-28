# How much must 15 tell 30 to reconstruct its count?

On the sixteen four-grant preparations of bounded Level 202 opening 1501, observer 30 already knows its own regional count `Y`. Observer 15 knows the other count `X`. With three mounted codes, 30 recovers `X` exactly in all 48 native continuations. The number of payments it hears from 15 changes with the correlation between the counts. [Source preparation](../../README.md) · [Deposited words and local marks](books.json.gz) · [Dated readings](readings.json)

## 2a · One paid return per digit

As in the [count experiment](../../parity_report/README.md), a child reports its count to its parent in whole three-door turns. Each root collects the child reports before either root issues a payment. They have made zero payments across 15–30 at that point. Observer 30 now sends its count parity as a hint, and 15 sends a prefix word identifying its count. In each digit slot a single complete turn in the first or second window transmits zero or one. The recipient brackets the windows with its own local admission entries. Both ends of every receipt agree on its ticket. Every source arm and code has the same 217 additional units. The apparatus supplies the code, service windows, funding and their local marks. [Enrolled comparison](PLAN.md) · [Native acquisition](acquire.py)

For the code expecting equal parities, when 30 reports an odd count, 15 sends `100`, `0` or `101` for its own count zero, one or two. When 30 reports an even count, the corresponding words are `00`, `01` and `10`. On placement 5, 30 learns that 15's count was one from ticket (15, door 2, ordinal 620), at 30's credit 1811. On placement 13, 30 knows the same hint and hears three consecutive ordinals 620–622 at its credits 1811–1813. The first ticket falls in the second digit window, and the word now reports zero.

Write `t` for the supplied change in the frequency of preparations. A placement with even combined count has weight `(1+t)/16`, and one with odd combined count has weight `(1−t)/16`. On all three codes, 30 spends one cross-door hint payment, and 15 pays exactly one cross-door payment per forward digit. Each such digit costs three issues at 15 across its three doors. At `t=1/2` the observed counts give these ensemble means.

| How 15 uses the hint | Mean forward payments | Slope per unit of t |
|---|---:|---:|
| Expect equal parities | 7/4 | −1/2 |
| Expect opposite parities | 9/4 | +1/2 |
| Use a fixed even hint | 2 | 0 |

On the independently enrolled [four-arm volume comparison](../../matched_regions/README.md), the equal-parity code spends 2, 1, 3 and 2 forward payments on placements 0, 9, 1 and 8. Increasing each of the first two exposures by ε/2 and decreasing each of the last two by ε/2 changes the mean cost by −ε. Each regional count keeps its histogram. The opposite code gives +ε, and the blind code gives zero. These continuations share the original source clearings with the volume surveys.

Every receiver decodes the right count in each control. Total grants match across codes and settings. The alternatives have different spent work and retained stock. [Independent ticket and balance checks](read_cost.py)

## 2b · The information response of the shared face

All nine count pairs occur with positive probability for `−1<t<1`. Given any fixed list of 30's counts, exactly `3ⁿ` different lists of 15's counts remain possible in `n` independent repetitions. Thus the largest required alphabet for exact transmission has zero slope throughout. The **average length** of a prefix word responds differently. Hold fixed the protocol in which 30 first supplies its parity for each use and every forward digit uses one of the two paid windows. The prefix condition makes the data word self-delimiting. Other uses of timing or admissions are separate instruments.

For the observed count table, write `q=(1+t)/2` and let `h₂` be binary entropy in bits. The parity of `X` agrees with that of `Y` with probability `q`. When `X` is even an additional fair choice distinguishes zero from two. It is even on half the exposures. The conditional entropy is $H(X\mid Y)=h_2(q)+1/2$ bits, and $H(X)=3/2$ bits. The conditional entropy derivative is the negative of the change in mutual information because the marginal remains fixed.

Here is a finite way of approaching that derivative. Build a block prefix code for the equal-parity reference `t₀=1/2`. In an independent block of size `n`, let `M` count parity matches and `E` count even `X`'s. The reference conditional probability of a particular count string given the hints is `3ᴹ / 2^(2n+E)`. Rounding its negative base-two logarithm upwards gives the integer length

    L = 2n + E − floor(M log₂ 3)

For each fixed hint sequence, the sum of `2^(−L)` over all strings is at most one because each term is at most its reference probability. A binary prefix code with those lengths therefore exists. A concrete assignment orders the words by length and then lexicographically, allocating consecutive leaves of the binary tree at each depth. At the reference the conditional entropy lower bound for any lossless prefix code follows by applying relative entropy to the normalized weights `2^(−L)`; rounding costs less than one extra digit per block. This gives the least asymptotic forward rate within this coding convention. Reverse hints cost exactly one further crossing per symbol.

The derivative also has a finite bound. The rounding error `R=L+log₂ P_{t₀}(Xⁿ|Yⁿ)` lies in `[0,1)`. The score (log-likelihood derivative) of the `n` independent parity comparisons has mean zero and variance `n/(1-t₀²)`. Thus the change in expected rounding error per symbol is bounded by the product of the standard deviations divided by `n`, at most `1/[2√(n(1−t₀²))]`. The ideal reference length has slope `-log₂(3)/2` digits per symbol since the expected number of matches changes at `n/2`. At the negative reference use the code favoring opposite parities and reverse the sign. For example, at the positive reference the exact finite sum gives −0.875 at `n=2`, −0.7918062 at `n=32`, and the limiting response is −0.7924813 digits per symbol. For the four-arm exchange, the match probability changes at one per unit ε and the even-count frequency stays fixed. The displayed cost derivative therefore doubles, approaching −log₂ 3 per unit ε for the count register at this reference. The single-symbol payments were executed. The block figures follow from the measured single-use probabilities with independent re-preparation and lossless memory across uses. [Exact integer-length checks and finite sums](read_cost.py)

With the count register and the three physical regional balances, [the interface identity](../README.md) requires `2η A'_F=−I'` when volume terms cancel. In nats, the limiting expected forward payment slope above gives precisely `−I'` on this menu. This derives an operational quantity with the required response without fitting a geometric reading. Identification of that quantity with twice the normalized *proper area* of the common face, stationarity of the relevant physical regions and calibration against independent transverse measurements remain open. The single-symbol controls give different work slopes on the very same source preparations. The [finite-stock theorem](../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) also requires the reference frequencies to match the independently counted completion multiplicities for saturation.

Run `python3 -I -S -B read_cost.py` to check the comparison. Run `python3 -I -B acquire.py` with NumPy and a C11 compiler to repeat the 48 native continuations.
