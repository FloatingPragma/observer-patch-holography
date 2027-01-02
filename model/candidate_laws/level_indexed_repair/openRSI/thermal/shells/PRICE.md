# One observer tests a clock against work and returns

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Can observer 19 time an instrument at 10 and returning marks from 40 by the same rule? Yes, on the two preparations below, if the price per entry of 10 can depend on the payer placement. Even then the proposed energy budget forces the two kinds of return at 19 to differ by **more than 5.97%**. A stationary signal with equal total delay on these trips fails this test.

The signed order and exact mark matches are measured. The clock rule, uniform instrument, passive interpretation and budget are hypotheses. The rule and tests here were developed after seeing the records. [Exact replay](price.py) · [Instrument and preparation](../../phase_marks/ENCLOSED.md) · [Timing records](BOTH.md) · [Period proof](WARNING.md)

## The clock at 19

At each receipt take the latest receipt of 40 in its signed payment past, relative to clearance and floored at zero. This is reconstructible from matched books. In the later timing tests we also check the native carried marks. Time a gap according to the **increase** in this number. Require positive prices.

Use the [104 contrast](../../phase_marks/ENCLOSED.md) with 103 units added at 10. Match each directed issue and receipt by ordinal and propagate the latest predecessor and earliest successor. All 144 comparisons give the same table except for the indicated priority difference. A dash means no successor in the book.

| Receipt at 19 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Latest 40 | 0 | 4 | 4 | 7 | 10 | 10 | 13 | 16 | 16 | 19 |
| Last preceding entry of 10 | 4 | 35 | 46 | 66 | 93 | 104 | 123 | 150 | 162 | 181 |
| First subsequent entry of 10 | 49/50 | 49/50 | 107 | 107 | 107 | 165 | 165 | 165 | — | — |

Entries are numbered from one.
Write w for the price of an advance of four, x for three, y for zero. The nine gaps cost $w,y,x,x,y,x,x,y,x$. Thus the span is $T=w+5x+3y$. The share from receipt 2 to 8 is $(4x+2y)/T$. Any nondecreasing price gives at most two thirds. Even allowing separate nondecreasing prices at the three phases of the local door cycle has this limit. Only the initial advance differs between the three cycles.

## Uniform entries at 10 give a sharp budget

In 19's units let the translated date of entry j at 10 be $j-h$. Fix 19's first receipt at zero. The last two rows bracket every required date strictly. This condition suffices because all comparable fixed dates then respect the order. The other events of a finite order can be inserted between their predecessors and successors.

With ordinary priority, receipt 2 requires $w+h<49$. Receipts 8 and 9 require $w+2y+4x+h>150$ and $w+3y+4x+h>162$. Hence

$$
 2y+4x>101,\qquad 3y+4x>113,\qquad T>3y+5x>132.25 .
$$

The last bound uses weights 3/4 and 1/2. It is sharp. Take $w=\delta$, $y=12+\delta$, $x=19.25$ and $h=49-2\delta$. The replay checks every inequality, weakly at zero and strictly at 0.1, hence strictly throughout $0<\delta\le0.1$ by affinity. Both priorities work. The span is $132.25+4\delta$.

**Cost of the instrument.** Require the [closed passive reading](../../phase_marks/MANY.md) with 185 equally spaced samples and certain answers. Every later answer differs from the first, including the two merged answers. Therefore for the spectral probability of $s=(E-E_0)/(2\pi\hbar)$ in unit gaps, the first 184 Fourier moments vanish by orthogonality. Its mean is at least $92/185$.

To see this, interpolate s on the circle by a real trigonometric polynomial of degree 184 matching s at $k/185$ for $k=0,\ldots,184$ and its derivative at the 184 positive nodes. These 369 constraints determine the polynomial. A nonzero homogeneous solution could have at most 368 zeros counting multiplicities. The derivative of the error (s minus the interpolant) has mean one. Its 184 node zeros and 184 intervening Rolle zeros exhaust that same limit. They are simple. The error increases from zero at the last node to one at 1. Thus each positive node is a minimum and the interpolant lies below s on $[0,1]$, hence on the whole positive axis by periodicity. Its expectation is its constant term, also its average over the 185 nodes, $92/185$. Uniform spectral weights on those nodes attain it by the [Fourier instrument](../../phase_marks/ENCLOSED.md).

The infimum of mean excitation times T in units of $\pi\hbar$ is therefore $24334/185$, about 131.54. At $\delta=0.1$ the product is $122038/925<132$. The share at 19 is **2024/2653**, about 76.29%. This is a deliberately nonmonotone calibration. Its short first gap is essential.

## A second reading on the same clock

Transfer the ratio x/y to the [balanced command 1 experiments](BOTH.md) funded at 3 and 10. Allow a new common unit. The marks starting at 19[5] and 19[8] return at 19[9] and 19[11]. The same patterns recur every six receipts. Their times are $3y+x$ and $y+2x$. Under the proposed budget of 132,

$$
 T\le132\cdot185/184=6105/46,\qquad
 x<T-113\le907/46,\qquad y>(113-4x)/3>785/69 .
$$

Therefore $(3y+x)/(y+2x)>7431/7012$. The fitted example gives **1111/1012** on all 490 pairs from the two sizes and both priorities. The count verifies the mark pattern. Proper time still needs an independent test. The [equal-price fit](ROUTE.md) instead needs $x=2y$. A measured ratio near one would challenge the joint hypotheses. Variable handling could explain unequal returns even with constant propagation.

## Can the example respect the whole order at every balanced size?

Yes, with one relative price per placement. Use twentieths of the preceding time unit. At 19 give no advance 242 and advances one through three 385. Use 2 for four or more. Place 19's first receipt at zero. The [two bits at 23](BOTH.md) identify the row on reconciliation.

| Payers | Entries m of 10 per repeat | Price per entry of 10 | Subtract from 10's dates |
|---|---:|---:|---:|
| 3, 10 | 116 | 869/29 | 242 |
| 3, 38 | 66 | 158/3 | 242 |
| 21, 10 | 86 | 1738/43 | 121 |
| 21, 38 | 36 | 869/9 | 121 |

**Necessity.** For equal grants of any positive multiple of 20 per payer, use the [service recurrence](WARNING.md) with both priorities. Another 40 per side inserts one block with 12 more receipts at 19, four advances of three and eight zero advances. The price is 3,476. Each block has a signed crossing from 19 to 10 and one from 10 to 19. The resulting upper and lower bounds on the free offset both translate by m times the uniform entry price minus 3,476 per block. If that drift were nonzero the first and last bounds would conflict for sufficiently many repetitions, even allowing a new offset per purchase. Thus the price must be $3476/m$.

**Sufficiency.** At each event propagate the greatest fixed date among its predecessors, including the preceding local event. Check that any new fixed date strictly exceeds this value, then carry that date. The reader checks complete grants 20, 40, 60 and 80 against the archived books. At the repeating cut the eight propagated dates after two extra blocks are exactly those after one plus 3,476. The next doors, lane and residual stocks agree after accounting for the added funding, and both carried counts shift by 12. Thus another identical block preserves the test by translation. The tail after the cut is the same as in the corresponding 60 or 80 case with all fixed dates translated. The 16 and 56 unit prefixes in the proof are the saturated prefixes from WARNING, used before clearance. The reader also checks the full signed orders at 1,820 and 3,120 per side.

This constructs dates for the two specified readers. It does not establish an autonomous instrument on the law, a gravitational source, the fraction of the return spent travelling or an optical angle. Run `python3 -IBS price.py` here.
