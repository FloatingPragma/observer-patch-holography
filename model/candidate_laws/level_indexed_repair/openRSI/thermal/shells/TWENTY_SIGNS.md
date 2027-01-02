# The twentieth earlier posting decides which clock rates can fit

**2a and 2b · OW-26 and OW-27.** On pulses 16 and 23 of one preparation, 381 and 1360 can compare their complete receipt orders. For a clock pricing a receipt gap by its signed contacts and a fixed length of earlier history, the result is sharp.

* With **nineteen or fewer** earlier postings no positive rate on either pulse works, even allowing the rates to change between pulses.
* With **twenty or twenty-one**, a comparison fits **if and only if** 381's rate relative to 1360 increases from pulse 16 to 23. Any strictly positive increase works. The measured intervening payments give this sign in the [weak harmonic proposal](HARMONIC.md).
* With **twenty-two**, every positive relative rate ratio fits, including no change or a reversal.

This answers a question left by the [eight-entry fit](BRACKETS.md). A clock can fit one pulse and fail on two pulses of the very same preparation. The direction is conditional on the stated memory and rate hypotheses. A proper-time comparison remains to be established.

[Signed comparisons and exact checks](triad_cycles.py) · [Paid paths](receiver_843.json.gz) · [Three observers on the same preparation](TRIAD_CYCLES.md)

## What the observers compare

Use [opening 1477](RECEIVER_843.md), bounded Level 202, placement zero, stock one. Supply 8,192 at 2124 and clear. Admit 23 successive single units at 843 with clearance after each. Match the original payments along the unique live chain of each pulse. The numbers below locate receipts within that chain. They give strict order in the proposed comparison. No number is a date.

For each observer give a single table of positive durations, indexed by the local receipt, the intervening issue and the next receipt, with m preceding signed postings. Count contacts, direction and five-label mask. Include earlier probes in that local memory. Apply the same table on both pulses. We set no price for an interval that contains a clearance between pulses. Compare by a positive affine transformation on each pulse, with free origins and free positive rates. This test uses only the two observers' receipts and only requires their strict chain order. The windows were selected retrospectively.

| Gap | Station | Pulse 16 | Pulse 23 |
|---|---|---|---|
| I | 381 | 574–1244 | 286–288 |
| J | 1360 | 939–1207 | 159–533 |
| K | 381 | 318–568 | 288–832 |
| L | 1360 | 283–939 | 653–655 |

Each pair matches through nineteen preceding postings under both priorities. At the twentieth earlier posting **only L changes**. The [replay](triad_cycles.py) checks each word and the ordering at both ends. The native check reads the full bytes, including the mask, in both traversals.

## Why any nineteen-entry rule fails

Write $r_j$ for the local rate of 381 relative to 1360 on pulse j. In 1360 units the duration of I is $I/r_j$. The first comparison has I strictly surrounding J, then J strictly surrounding I. With equal durations for the two occurrences of each local word,

$$
I/r_{16}>J>I/r_{23},\qquad r_{23}>r_{16}.
$$

The second comparison has L surrounding K, then K surrounding L. Thus

$$
K/r_{16}<L<K/r_{23},\qquad r_{23}<r_{16}.
$$

No two rates fit. The contradiction allows arbitrary gains, arbitrary price functions of the stated words and different rules at the two stations. It depends on both strict containments and cross-pulse transfer of durations. With twenty entries the first comparison survives and still forces an increase.

## An independent quantum reading without a memory rule

The four containments give a test even if the proposed table is discarded. Keep the positive affine comparisons within each pulse. On fresh matched preparations run the [two-moment transition scan](TURN_SCAN.md) separately between the two marked receipts of each gap. Use an unwrapped positive angle, recovered by varying the frequency on repeated trials. A single fringe leaves whole turns ambiguous. Require a linear frequency setting, stable preparation, a calibrated readout and no change of the recorded probe path or exposure. Each station may set its own frequency. Hold it fixed across its two gaps within one pulse.

Write $I_j,J_j,K_j,L_j$ for the measured angles at the same reference setting within each station on pulse j. They are proportional to local durations. The unknown frequency and the affine conversion both cancel in the following **two predictions for the angle held out at 1360**,

$$
J_{16}<L_{16}\frac{I_{16}}{K_{16}},\qquad
J_{23}>L_{23}\frac{I_{23}}{K_{23}}.
$$

Indeed the common duration of I exceeds J on 16 while K is shorter than L, and both inequalities reverse on 23. Thus with the other three scans one can bound the fourth before reading it. For positive measurement intervals use the upper ends for L and I and the lower end for K to obtain a conservative upper bound on 16. Reverse those endpoint choices for a lower bound on 23. Failure would challenge the affine comparison or the supplied scan conditions even for unlimited memory.

**To test the rate change itself**, keep each station's transition standard stable between pulses as well. Put $D_I=I_{23}/I_{16}$ and similarly for J, K, L. The same containments, now applied to I versus J on both pulses and K versus L on both, require

$$
\boxed{\frac{D_I}{D_J}<\frac{r_{23}}{r_{16}}<\frac{D_K}{D_L}}.
$$

For example, a lower endpoint of at least one for $D_I/D_J$ forces an increase even without exact equality of the two I readings or of the two J readings. At twenty entries the table predicts $D_I=D_J=D_K=1$, so **$D_L<r_{16}/r_{23}$**. If the readout errors straddle the decision boundary, carry both alternatives. The native books establish the interval matches and containments only. No transition scan was supplied by the acquisitions.

## How to fit every increase at twenty

Set $r_{16}=1$ by choice of the local units. For any $t=r_{23}/r_{16}>1$ take $n=6/(t-1)>0$ and $a=4+12/n$. Use the following local dates in receipt order. Negative dates just reflect free origins. Each adjacent difference is one price in the table.

| Pulse | Station | Receipt positions | Local dates |
|---|---|---|---|
| 16 | 381 | 318, 568, 574, 1244 | $1,\ 1+a,\ 2+a,\ 5+a+n$ |
| 16 | 1360 | 19, 39, 41, 159, 281, 283, 939, 1207, 1209 | $-5,-4,-3,-2,-1,0,\ a+3,\ a+3+n,\ a+4+n$ |
| 23 | 381 | 284, 286, 288, 832, 834, 836 | $1,\ 2,\ 5+n,\ 5+n+a,\ 6+n+a,\ 9+2n+a$ |
| 23 | 1360 | 155, 157, 159, 533, 653, 655 | $-2,-1,0,\ n,\ n+1,\ n+2$ |

The reader checks that these are all receipts at the two stations within each pulse. For matching keys, equality of prices at three distinct values of n proves equality identically. After multiplication by n the price difference is a polynomial of degree at most two. All prices are positive.

On pulse 16 the last three readings at 1360 lie strictly between 381's last two. On 23 multiply 1360's dates by t to compare in 381 units. Its three positive dates then start at $n+6$ and end at $n+8+12/n$. They lie strictly between $5+n$ and $5+n+a$ as required. The other crossings follow immediately from the origins and signs. Hence all increases work. The table is a witness of consistency. It is chosen given t and cannot serve as an independent measurement of it.

## At twenty-two the direction becomes free

The 21st earlier posting still leaves both I and J equal. At 22 the J words differ and the direction is no longer forced. For **any** $t>0$ put $a=4+2t$ and $b=7/t$. Use the same four lists of receipts as before with the following local dates.

| Pulse | 381 | 1360 |
|---|---|---|
| 16 | $1,\ 1+a,\ 2+a,\ 6+a$ | $-5,-4,-3,-2,-1,0,\ a+3,\ a+4,\ a+5$ |
| 23 | $1,\ 2,\ 6,\ 6+a,\ 7+a,\ 11+a$ | $-2,-1,0,\ b,\ b+1,\ b+2$ |

On pulse 16 the final three receipts of 1360 fit strictly between $2+a$ and $6+a$. On 23 the three positive dates of 1360 become $7,7+t,7+2t$ in 381 units, strictly between 6 and $6+a$. All other crossings again have the required order. Multiplication by t makes each local price a polynomial of degree at most two, so the exact checks at three distinct positive t suffice to certify all required equalities. A clock with access to more history may ignore the extra entries.

Thus the timing sign selects between physical proposals only if the observers have independent grounds to use these shorter words. Even on the same full receipt order, more local information can support either sign.

## Predict the sign from the interventions

Let $\Psi$ be the [harmonic continuation](HARMONIC.md) of the measured issue counts divided by three. Suppose the weak stationary clock proposal applies separately to each pulse with a fixed positive small coupling $\eta$. Then up to a common fixed gain the rate ratio has expansion

$$
r_j=1+\eta(\Psi_{1360,j}-\Psi_{381,j})+O(\eta^2).
$$

Freeze the comparison immediately before each pulse. By linearity all earlier payments cancel in the change of the coefficient. Only pulses 16 through 22 enter. Applying the [same bounded numerical calculation](harmonic.py) to their actual issues gives

$$
0.19785 < \Delta(\Psi_{1360}-\Psi_{381}) < 0.19787 .
$$

If instead both readings use clearance after the respective pulse, pulses 17 through 23 give a change between 0.14278 and 0.14281. The numerical error bound is below $10^{-6}$ per value before display rounding. Either convention therefore predicts the required increase for sufficiently small positive coupling. The conventions give different magnitudes. A comparison that changes during a pulse is outside this test.

**Longer control.** At 381 the same I on pulse 16 matches 208–220 on pulse 20 through 33 earlier postings. At 829, 1220–1228 on 16 matches 46–256 on 20 through 33. The former 381 gap surrounds the 829 gap, then the reverse. This one comparison still requires an increase of 381 relative to 829 at memory 33. At 34 the 829 words differ. We have not fitted those two complete orders at that memory.

Run **python3 -IBS triad_cycles.py** or, with the model environment, **python3 -IB triad_cycles.py --native**. The inputs and consequences apply to these probes on donor 2124. They leave clocks using other information, including carried reports or the whole local book, and nonstationary comparisons open. A measured source energy, release and metric calibration are separate premises.
