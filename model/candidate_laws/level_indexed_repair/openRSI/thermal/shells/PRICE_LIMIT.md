# One paid answer separates two clock predictions

**2a and 2b · OW-03, OW-26 and OW-27.** After an early purchase on **3508**, observer **4720** records that **4509** paid it at credit 333. Use that one answer to test a clock on an **untouched 4947**. Start at 4720's credit 330, split at 334 and end at 335. What share of the elapsed duration falls after the split?

* A [price for each pair of sectors](SECTOR_PAIRS.md) explaining that answer by the [published four-interval rule](../../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/THREE_CLOCKS.md#what-to-read) requires **less than 115/403**, about 28.54%.
* The [three observers' contact counts and fixed local turn times](THREE_STATIONS.md) give **11/34**, about 32.35%, for every remaining choice of their clocks.

The gap exceeds 3.8 percentage points of the duration. The law supplies the paid answer and the payment chains. Both conversions into elapsed time remain hypotheses. We chose the comparison after inspecting the records. The timing measurement is still to be made.

[Matched returns at 5170](#a-comparison-that-needs-no-contact-balls) · [Exact reader](price_limit.py) · [Untouched chains](COMMON_RATES.md) · [Purchases](PAID_RETURN.md) · [Controls](EQUAL_STOPS.md)

## One new comparison

Use bounded Level 202 opening 1477, placement zero and stock one. Clear 8192 each at 732 and 2124 together. Release one unit at the indicated launcher. For the early question E give 4720 one additional unit after its third new posting. E asks whether 4505 pays it at credit 333. For the late question L give that unit after posting seven and ask whether 4941 pays it at 334. Use separate fresh copies for the two purchases and for every untreated comparison. Both priorities give 4509, 4505, 4941, 4509 as the first four payers at 4720 on the early test of 3508, hence E = 0.

Use the [three binary means](SPLIT_SCAN.md#predict-a-third-probability). Call the intervals before and after the split U and T. The proposed probe responds only to total exposure. On fresh copies use a uniform random strength on U alone, then an ordinary U followed by a random strength on T, then a single random strength over both. Withhold the third mean. From the first and second means A and B predict the third as $A+\theta(B-A)$ with $\theta=T/(U+T)$. On 4947 the predictions differ by more than $(11/34-115/403)|B-A|$ for nonzero contrast. A flat probe gives no discrimination.

There are also two readings on one untreated release 3323.

| Release | Observer | Start, split, end credits | Counts U, T | Count fraction | Sector price upper limit |
|---:|---:|---|---|---:|---:|
| 4947 | 4720 | 330, 334, 335 | 92, 44 | 11/34 | 115/403 |
| 3323 | 4720 | 330, 332, 333 | 40, 54 | 27/47 | 101/187 |
| 3323 | 4300 | 371, 373, 374 | 50, 44 | 22/47 | 93/200 |

Neither release is among the nine with a free subtraction in the [three-station result](THREE_STATIONS.md). On 3323 the covered credits are on different books. No shared start or common interval between stations is assumed.

## Why the limits hold

On the untouched release at 4720 let a, b, c and d be the consecutive durations from credit 330 through 334. Use a fixed vector p of nine positive prices, one per ordered pair of credit sectors on successive working receipts, in row order 00 through 22. Keep relative prices across releases and stations. A fixed change of unit at a station cancels. The rule predicts E when $17c>21d$ and L when $65a+6c+22d>91b$.

Explaining just E on 3508 requires $m\cdot p=21d-17c\ge0$ with

$$
m=(-26,-47,16,-5,-43,-30,-64,33,-52).
$$

Now use U and T also for the corresponding nine count vectors. For the first line they are $(8,8,16,16,7,6,7,15,9)$ and $(2,7,5,6,5,5,6,3,5)$. The comparison is componentwise.

$$
115U-288T-25m=(994,79,0,237,440,0,677,36,895).
$$

Taking the dot product with p gives $115U>288T$ in time units. For the next two lines use $101U-86T-11m$ and $372U-428T-29m$. The [reader](price_limit.py) verifies every cell. Each upper limit is sharp **given only that one answer**. Each remainder vanishes at two cells with opposite signs of m. Concentrate on those two with weights making $m\cdot p=0$, then add an arbitrarily small positive multiple of the strict example below.

**Control on other matched releases.** At 4300 compare those same three marks on 4093 and 3892. Their U vectors agree. Write X and Y for their respective last intervals. Now

$$
46X-47Y+83U-5m=(157,121,0,142,159,0,169,0,108).
$$

Thus $46X/U-47Y/U+83>0$. At the count fractions $24/25$ and $53/55$ this expression is $-117/2$. Even increasing the first fraction by $1/1100$ and decreasing the second by as much gives $-408/1763$ after converting fractions back to ratios. At least one fraction must change by more than $1/1100$.

## A comparison that needs no contact balls

**Observer 5170 has exactly the same signed book and delivered packets on 4947 and 5172.** Use credits 216, 217 and 218. Starting with the preceding payer, the two paths agree step by step.

$
5401 \to 5170 \to 4947 \to 5170 \to 4945 \to 4724 \to 4945 \to 5166 \to 4945 \to 5170.
$

Any fixed prices on consecutive triples, including the waits, give the **same second fraction** on these two trials. So does any repeatable timing function of the identical inputs at 5170. With sector prices explaining E on 3508, the second fraction on 4947 must exceed the one on 5172 **by more than 5/76**. This compares two local ratios. The clock units can differ across trials.

Ask the middle worker 4947 which credit it saw between the first two marks. It saw **229** on the first release and **230** on the second. The corresponding first intervals are $X=p_{01}+p_{11}$ and $Y=p_{02}+p_{21}$. Both second intervals have price $Z=p_{10}+p_{02}+p_{21}+p_{12}+2p_{22}$. Then

$
38(Y+Z)-43(X+Z)-m\cdot p=(26,4,17,0,0,25,64,0,42)\cdot p>0.
$

The ratio of the two second fractions therefore exceeds $43/38$ and the smaller fraction $Z/(Y+Z)$ exceeds $1/2$. Their difference exceeds $5/76$. The limit is approached by taking just $p_{11}=33$ and $p_{21}=43$ and adding a vanishing positive multiple of the strict table below. As a control on a different launch, 5403 repeats both vectors of 5172. The paid answers E and L at 4720 are 00 on all three launches. The test separates what two descriptions predict for an additional probe even though those purchases and the entire local record at 5170 agree.

**A prediction that can already be checked.** Reverse the argument. Require a repeatable second fraction on identical books at 5170 and the same relative sector prices for both observers. Then $X=Y$, so $17c-21d>5(X+Z)$ on 3508 in common units. The proposed rule predicts **4505** at 4720's credit 333 after the early purchase. The signed receipt gives **4509**. Even allowing a difference of up to $5/76$ in the two fractions still forces the wrong payer. This excludes that combination of assumptions using the present records. An independent timing probe would help locate which assumption fails.

[Changing the rule](PRIORITY_TIE.md) allows equal fractions while getting every original purchased pair right with payment counts. On a changed preparation even this second rule fails.

## How many paid answers can one table explain?

Require **both answers** on each of the 43 releases. The exact maxima are **40** at ordinary priority and **41** at reversed priority. The same table $(6,2,28,4,6,20,2,34,6)$ attains both. It misses 3323 and 4294 on both and also 5401 on ordinary priority. This includes getting all eleven original pairs right. Each price has the required sector residue $j-i$ modulo three for the [sharp clock](SECTOR_PAIRS.md#a-counter-and-a-clock-hypothesis).

For the upper bound orient each E or L expression towards the actual answer. For yes take the coefficients as written with all terms on the left. For no negate them, as for m above. A correct answer requires nonnegative dot product with p, strictly positive for yes. The table lists sums of these oriented vectors. Each has all nine entries nonpositive with at least one negative. Thus at least one release in each row must fail.

| Priority | Sum |
|---|---|
| Either | L3697 + 8 E3323 + 2 E4093 |
| Either | E3508 + E4294 |
| Either | E3323 + E4294 |
| Either | 7 E3323 + 3 E4093 + L5636 |
| Either | 76 E3699 + 93 E4294 + 6 L5638 |
| Either | 9 E3323 + 2 L3697 + 11 E5873 |
| Ordinary | L5401 + 5 E3508 + 3 E5873 + E4093 |

The first two rows use disjoint releases. If only two fail, they must come one from each row. Of those six pairs, only 3323 and 4294 meet every one of the first six rows. They miss the seventh.

**How different must the prices be?** Every 41-pair fit on reversed priority gets L3321 and E3508 right. Add 15 times the first oriented vector to 187 times the second. The positive coefficients sum to 5,188 and the negative ones to −38,934. Thus the largest price divided by the smallest must be at least $19467/2594$, just over 7.5. Equality is possible. Use $(5188,5188,38934,5188,5188,22607,5188,38934,5188)$. Both comparisons tie and correctly predict no. This contrast minimum is for unrestricted positive prices. The table attaining it need not run a sharp sector clock.

Run **python3 -IBS price_limit.py**. These are retrospective bounds on one prediction rule. They leave other observers, clock constructions and responses to purchases open.
