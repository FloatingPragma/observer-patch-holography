# How long can the active prices agree?

**Through visit five, sharply**, if the lower first gives a different
position distribution at four. This needs three colours. With two, even
the products of the exchange signs at visits three and four suffice to
exclude it. If the lower can already differ at three, agreement through
six is possible. Seven price distributions settle every later lower
position probability on the free guide.

[Apparatus and native replay](quiet_price.md) · [Source comparison](four_taps.md) ·
[Exact rows](price_mask.json) · [Calculation](price_mask.py) ·
[Independent tests](test_price_mask.py) · [Finite algebra](PriceMask.lean)

## 2a · Records and controls

Use the [five Level 4 holders](five_sites.py) in path order 2967, 2964,
2996, 2984, 3028. The lower starts at 2. The four positive letters
occupy 0,1,3,4. With fluxes +2,−2,+2,−2 on 01,23,12,34 every layout
has electric price 16/108. Match the local counts from before A, then
alternate A (01,23) and B (12,34) with that fixed exterior.

On fresh copies measure the two commuting full exchange signs just
before visit t, or a lower position just after. No earlier readout.
Write Lₜ and Pₜ for the **contrasts** of the sign sum and product. They
determine the change of the whole distribution of the number of odd
answers, hence the active total price. Both individual means and Pₜ
determine the ordered joint law. This does not test joint histories or
the fluctuations of work across a switch.

Compare preparations with identical reduced inputs on every proper
subset of the four positive slots. The difference can be arbitrary
subject to this constraint. Let dₜ be the contrast of lower probability
at holder 2996. The table uses the signed coefficient, **half** the
difference between plus and minus parity as in [the coefficient
calculation](tap_coefficient.md).

| Last visit with identical ordered joint laws so far | d₃ | d₄ | First changed product |
|---|---:|---:|---:|
| 4 | 0 | 3/3328 | −37/3328 |
| 5 | 0 | 15/77056 | 165/308224 |
| 6 | 33/139904 | 195/559616 | 19479/11192320 |

These are distinct supplied launches. The [receipt](price_mask.json)
lists the lotteries. D,Z have diagonals (0,1,−1),(1,−1,0). U,V are
Y₂₃,Y₁₃ with Yₐᵦ=i(|a⟩⟨b|−|b⟩⟨a|), and X exchanges 1 and 3, zero
on 2. Draw a term with probability proportional to its absolute integer
coefficient. Use its four ±1 eigenletters for uniform input signs,
flipping the first sign for a negative coefficient. Retain all draws
and pool before comparing. A term contributes its tensor product divided
by 16 with its signed weight. The first example needs **−UUVX**.
Changing only that sign already changes P₃ to 1/208.

## 1 · What the prices force

With two colours in a common plane, even allowing complex inputs,

    d₄ = P₃/4 − P₄/2.

The full position contrast is (0,−d₄,d₄,0,0) and all earlier ones
vanish. The same holds for real three-colour contrasts. With arbitrary
three-colour inputs the exact replacement is

    88 d₄ = 130 d₃ + 11 P₃ − 22 P₄ + 32 P₆ + 70 L₃ + 160 L₄ + 160 L₅.

Here d₃=0 implies the same fourth position pattern. Thus with the first
signal at four and agreement through five, **P₆=11d₄/4**. Each measured
contrast in the identity accurate to ε costs at most 673ε in its
residual. This includes the error on L as a sum. No sampling accuracy
is assumed.

**Proof.** Pull any effect E back through a single active link S by

    E ↦ (E + SES + iES − iSE)/2.

Track the lower bra and ket positions and a permutation of the ordered
positive letters, then restrict both lower positions at launch to 2.
This includes the electric writes, uniquely fixed by position. Every
fixed point of a surviving permutation would give a proper-subset
measurement and drops out of the contrast. Only nine real coordinates
remain. In the receipt order use the three double swaps, then real and
negative imaginary parts of three oriented four-cycles. A string w sends
the word x to the word with entries x[w[i]]. Label the coordinates y₁…y₉.

The [integer recurrence](price_mask.py) gives the following rows.
The third position contrast is zero except for d₃=−(y₇+y₈)/16 at 2
and its negative at 3. The fourth changes at slots 3 and 4 by −d₃/2
each and vanishes at 0. Also

    256(d₄ − P₃/4 + P₄/2) = −48 y₇ + 8 y₉.

Real inputs kill the imaginary coordinates. So do products of four
traceless Pauli matrices since the trace of their product is real,
checked on all 81 basis products. For three colours the fourfold
antisymmetrizer is zero. Dropping fixed points gives the vanishing row
A=(1,1,1,−2,−2,−2,0,0,0). The second identity's residual is exactly
5A/4. Rows A, L₃…L₅, P₃…P₇ after multiplying each price row by
4^(t−1) have determinant −17021009920. Hence if these prices agree,
all nine coordinates vanish. The same permutation argument then gives
agreement of all future lower readings, without a time extrapolation.
The Lean check takes the rows from the exact Python calculation as
inputs. It verifies the two-colour implication, the balance and sixth
product, the five-visit example and the seven-visit elimination.

**Mean prices alone can stay identical indefinitely.** The last two
launch contrasts have y₄=y₅=y₆=0. In the formal swap expansion of
a single exchange sign pulled back by any sequence of these turns,
odd permutations have real coefficients and even ones imaginary.
This follows term by term since each extra transposition contributes
a factor ±i. Hermiticity kills the imaginary coefficients of self-inverse
permutations. Restricting to the lower at 2 preserves parity. Only real
four-cycle readings can remain, and these vanish for both contrasts.
Thus even mean switch debits can agree forever on this guide. The
difference lies in correlations. The seven-visit conclusion assumes
the stated order, flat electric price, identical proper subsets and
free motion. It supplies no gravitational calibration.

From the repository root with one BLAS thread run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.price_mask"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_price_mask"
cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/PriceMask.lean
~~~
