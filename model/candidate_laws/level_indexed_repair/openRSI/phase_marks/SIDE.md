# How much of W's clock is already in two entries?

**2a and 2b · OW-03 · whole Level 0 opening 5007.** On bid 3 the last two signed entries in W's free book determine the early answer for each permitted delay. They leave three visits with different late answers. If the tester can read these two entries for free, the sharp residual price of the early answers is **zero**. The full answers still require excitation on an autonomous device denied all other timing information.

[Twenty-five contacts](../../openwave/anchor_test/full_opening/release/early/ISSUES.md) · [What a reset measures](RESET_COST.md) · [Replay](side.py)

## A report W can form before the grant

Clear the occupied opening. Give one at 25 and one at 3 in succession, clearing each time. Use ordinary priority and release 96 each at 0 and 1 together. Mark the successive contacts of W, worker 35, from R25 through R37, where R is a receipt and I an issue. Number these starts from $j=0$ to 24. The grant at W and its response are on a separate copy for each question. As in the [issue test](../../openwave/anchor_test/full_opening/release/early/ISSUES.md#ten-questions-distinguish-the-25-contacts), an early question waits d further receipts, gives three units at W and reads whether the second new receipt shares its intake, for $0\le d<6$. The full list has 26 questions, including the early six.

W's [compact book](../../SPEC.md) on the free release has 192 entries, exactly sixteen copies of

    fc f8 fb f9 fc fa fb f8 fc f9 fb fa

Here fc and fb are one-unit receipts from 28 and 22. The three issue codes f8, f9 and fa pay one unit to 22, collection and 28 respectively. All payload masks equal 31. At R25 the most recent pair, in order, is fa fc. All twelve consecutive pairs around the cycle are distinct. Every fixed suffix length from 2 through 49 ending at a marked contact gives exactly the same twelve classes, since even the earliest mark has 49 release entries. The single last byte has just five values. These statements concern the compact contacts. A running total or a retained copy of the release start gives additional information.

For this bid the undelayed early bit is one precisely at pairs **f9 fc** and **fc fa**. In general the early answer is one just when $\lfloor j/2\rfloor+d=2\bmod 6$. Two entries determine $j\bmod12$ and hence every early answer. This rule does not require reading the counter. In contrast, the same pair fa fc occurs at R25, R31 and R37. Their new bits 53 through 58 on an immediate grant are 000000, 000001 and 100000.

**Control on the preparation.** Replace bid 3 by 7, with all other instructions unchanged. W has no compact contacts during the two setup grants on either bid and its entire free release word is identical. Yet at R25 the first five new company bits after the same grant are **00011** and **01100**, respectively. Even the second bit reverses. Knowledge of the bid matters. The free compact book alone cannot implement this prediction across bids. This comparison gives no equality of elapsed times or outside records.

## Give the tester only a specified report

Consider a residual predictor at W starting from a fixed preparation at R25, with autonomous finite generator $H_W\ge0$. At the marked contact give the tester only a classical report $s=j\bmod b$ in addition to that predictor. The apparatus for a question may select an effect according to s. At the same s it must use the same effect. All results must be certain. Include any information arriving during the subsequent wait or readout in this requirement. In particular, there is no updating external counter, correlated auxiliary input or outside drive to the residual device. This is a restriction to test on a physical apparatus. The signed trials establish the answer table.

The reports below can all be formed at W on this release. Supplying a report at no charge means its production and storage are **outside the residual accounting**. Whether a real instrument gets this information separately matters. Keeping a counter inside the predictor does not license deducting its cost.

Suppose the 25 starts occur at equal physical spacing $\Delta=T/12$, where T runs from R25 to R31. For each set of questions use the [least positive generator](RESET_COST.md) of all the residual effects, including each report setting and all continuous free translates. In units of $\pi\hbar/T$ the sharp mean excitation prices are

| b | Report available at readout | Early minimum | Full minimum | Full minimum if early is minimal |
|---:|---|---:|---:|---:|
| 1 | Nothing | 11 | 288/25 | 35/3 |
| 2 | Receipt or issue | 5 | 72/13 | 17/3 |
| 4 | Type and most recent payer | 2 | 18/7 | 8/3 |
| 6 | Type and most recent outgoing door | 1 | 8/5 | 5/3 |
| 12 | Both most recent signed entries | 0 | 2/3 | 2/3 |
| 25 | Contact number relative to R25 | 0 | 0 | 0 |

These minima reproduce the marginal answers on the 25 starts. They do not claim that the devices generate the actual payments, the waits or other joint records.

### Proof of the two separate minima

For a single trial with report s, two certain opposite answers to the same question force orthogonal supports of the residual preparations. The full questions separate every pair. With $n=1+\lfloor24/b\rfloor$ the n visits to report zero are thus orthogonal, spaced $b\Delta$ apart. The [equal-spacing theorem](PERIOD.md#a-finite-word-fixes-three-minima) gives
$$
 E_{\rm full}T/(\pi\hbar)\ \ge\ (12/b)(1-1/n).
$$
Use n equally weighted levels $2\pi\hbar k/(nb\Delta)$, $0\le k<n$. For each report separately its visits give distinct orthogonal Fourier rays, so a fixed projection onto the corresponding yes rays answers each question. This also attains the bound, since the least generator costs at most the whole generator.

For $b\mid12$ put $p=12/b$. The same proof with p instead of n gives the early minimum $p-1$. Indeed the early answers at a fixed report repeat every p visits. For every lag 1 through $p-1$ some two visits at that separation have different early answers. Undoing their common earlier evolution gives zero spectral moment at that lag, sufficient for the first p translates to be orthogonal. This last step matters for $b=1$ because adjacent receipt and issue can agree. The [replay](side.py) checks all lags. For $b=25$ no two starts share a report and a single static ray suffices.

### Which assignments can hold together?

For $b\mid12$ the equality case for the early generator $K_e$ restricts the occupied energies to $2\pi\hbar k/T$, $0\le k<p$. Thus it returns the initial vector at T and $2T$ in a purification. The [nested generator argument](SPLIT.md#comparing-two-energy-measurements) gives $K_f=K_e+J$ for the full list, with $J\ge0$ commuting with every early effect and $K_e$. Each of R25, R31 and R37 has report zero. Their three different late answers force the first two spectral moments of J at spacing T to vanish. Thus J costs at least $2\pi\hbar/(3T)$.

For equality take the early p-level clock and an independent equally weighted three-level clock of spacing $2\pi\hbar/(3T)$. Add their generators. The levels are $3p$ consecutive multiples of this spacing. At each fixed report the $n=2p+1$ visits occupy distinct orthogonal rays at steps $b\Delta=T/p$. Use only the first clock for the early questions and the joint yes rays for the additional ones.

Conversely, for $p>1$ the full minimum forces the early cost to equal that full price. On the n visits to report zero the full equality case gives n orthogonal positions spanning the occupied spectral components in a purification. Compress J to this span. The span reduces $K_f$ and every early effect for report zero, by the spectral decomposition and certainty respectively. The compression commutes with these restrictions. It is diagonal in the nondegenerate energy basis and hence constant along each cyclic diagonal of the position basis. As the reader checks, each nonzero cyclic shift changes some early answer on the n positions. Commutation with that effect kills the corresponding diagonal. The remaining scalar is zero since $0\le J\le K_f$ and the span contains a ground vector. Thus the initial mean of J vanishes. No requirement that the full minimum be achieved in nature enters this comparison.

### Without uniform durations

With only the sign supplied, R25 through R31 still share one report and are pairwise distinguishable. R32 adds another distinction. Thus the [seven-date theorem](SEVEN.md) gives $E_{\rm full}T>36\pi\hbar/7$ even without uniform gaps. With both recent entries supplied, the distinct visits R25, R31 and R37 still give $E_{\rm full}T>\pi\hbar/2$. The first two imply at least this price and equality would confine the full orbit to two spectral components, unable to furnish the third orthogonal vector. With the whole contact number supplied, zero remains attainable at arbitrary dates.

## A measurement that could locate the energy

Give an outside observer a b-level clock of spacing $2\pi\hbar/(b\Delta)$ producing the report, and W the n-level full-minimum clock above. Take independent equal-amplitude preparations. The outside observer pays $12(1-1/b)$ in the same units. Together the levels are the $bn$ consecutive multiples of $2\pi\hbar/(bn\Delta)$. At each start the outside report is certain. For question q use the joint effect
$$
 \sum_s |s\rangle\langle s|\otimes M_{q,s}
$$
with the outside position basis and W's conditional projections above.

Now let the outside apparatus also hold the n-level factor, compute the same answer and supply it to W. W can be idle between queries. Leaving the joint operators and preparation unchanged preserves every prediction on the displayed effects, even between the sample dates. The same holds for sequences if the corresponding measurement operations on both factors are retained. The second implementation permits an extra information channel beyond the stipulated report. No comparison of the marginal table alone rules it out.

For $b=12$ the two implementations have identical total mean excitation $35\pi\hbar/(3T)$, yet a calibrated ground reset confined to W, leaving outside energy unchanged, drops $2\pi\hbar/(3T)$ in the first and zero in the second. This is a test of location conditional on independently verified reset access. A reset allowed on the whole question algebra could include outside equipment in either case. The records supply neither such a local intervention nor a rest-energy or gravitational identification.

Run **python3 -IBS side.py** here to check the books, controls, report classes, spectral lags and finite constructions.
