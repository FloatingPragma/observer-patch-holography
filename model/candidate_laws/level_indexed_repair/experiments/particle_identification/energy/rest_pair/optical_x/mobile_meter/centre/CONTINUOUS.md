# Can two receivers count the input in one uninterrupted experiment?

**Yes, when P and Y are the only possible inputs.** Receivers 33360898 and 33363999 separately keep their books open before release, through the crossing and during the final purchase. They recover 217 and 577 on the two preparations whose [final words and repeating clocks agree](CLOCKS.md). There are 88 additional signal receipts at the first receiver and eight at the second. The calculation uses no copy of an earlier detector setting or blank flight.

On a third input the same two readers can mistake **two** grants for **three**. Their entire words agree in this control. A third observer sees one additional payment from P.

[Predictions](CONTINUOUS_PLAN.md) · [Preparations](sequence.py) · [Native acquisition](continuous.py) · [Signed books](continuous.json.gz) · [Independent replay](continuous_read.py)

## 2a · What the receivers buy

Use the [two adjacent faces](README.md) on level-indexed repair v0.1. This is the OPH reference law. The electric interpretation of the measured income remains open. On the prepared 1940 flight with X still holding the catch, give 386 single questions at 33363981. The last 384 marks identify the initial door setting for the comparison. Two preliminary questions set the start of the window so P and Y still face their registered successors after all 386. Recover payments to passive receivers into custody throughout the interrogation. Each funded interval payer continues to send its own mark.

Release X as on the original guide. We check the bilateral payment sequence and both local ordinals, including every extra receipt and issue made during setup. In each trial stop free service at the specified payment, apply the enrolled intervention and clear the workers. One turn of each pilot closes the intake. Buy the same 384 single questions again. There is no intervening reset. All questions and interval marks are paid. Counts give local dates only.

## 2b · From two words to the net inputs

For either receiver, give its exterior site price 495 and every other exterior site zero. Give each worker the average price of its three neighbours. In each row the entries follow the P and Y sides of the [contact pairs](PREDICTIONS.md). Each column gives prices in that receiver's own units.

| Workers | 33360898 | 33363999 |
| --- | ---: | ---: |
| Near | 41, 91 | 19, 14 |
| Next | 32, 232 | 43, 23 |
| Shared | 55, 110 | 110, 55 |
| Next | 23, 43 | 232, 32 |
| Far | 14, 19 | 91, 41 |

From each window **that receiver alone** recovers the door settings by the exhaustive word map. For a worker with next door $k$, sum its price minus the payee's price over doors $0$ through $k-1$. Sum over workers to obtain $F$. When a worker pays, this offset change exactly cancels the stock price difference at that payment, including the wrap at the third door. All working holdings are one at both ends.

Count $c$ signal receipts during intake and the final window. Let $h$ be the price of the question site on that reader. The input contribution is

$$495c+F_{\rm end}-F_{\rm start}-384h.$$

This endpoint correction uses the actual doors. It requires no average over starting settings or completed drive periods. The [nine-receiver experiment](../single_redemption/README.md) and [cumulative clock calculation](../receipt_phase/LIFT.md) give related readings using other instruments.

For net inputs $p,y$ at the near pair, the two numbers are $a=41p+91y$ and $b=19p+14y$. Thus

$$p=(91b-14a)/1155,\qquad y=(19a-41b)/1155.$$

The count is unique for finite P/Y admissions and withdrawals when both 384-mark measuring windows begin with one resident per worker and every grant and retirement during the intervening exposure is accounted for. The ten-worker word decoder was checked for all starting doors with those residents. Withdrawing a moving surplus from a site with two units leaves one resident there. A payment from P to Y is internal and adds no input. This measures where a surplus entered the instrument. It does not locate it afterwards.

| Preparation | Signal counts after the first window | Recovered $(p,y)$ |
| --- | ---: | ---: |
| Arrest before entry | 11, 70 | (0, 0) |
| Stop at P, Y or one payment later | 11, 70 | (1, 0) |
| Remove the surplus at P | 11, 70 | (0, 0) |
| Remove it at Y | 11, 70 | (1, −1) |
| Replace it there with a grant | 11, 70 | (1, 0) |
| Add 216 at P | 29, 79 | (217, 0) |
| Add 576 at Y | 117, 87 | (1, 576) |
| Supply a mixture before entry | 16, 72 | (23, 17) |

All twelve preparations were acquired on Level 202 collars 5, 6 and 7 for both circulation senses. The counts in the first five rows explain why retaining the positions of receipts matters. These are exact checks on the supplied apparatus with intact records.

### Removing an actual resident

A separate acquisition keeps the clocks running while P, Y, both, or neither are left empty. Start on the same 1940 flight, give the same 386 questions and stop at the seventh payment before entry. Park the incoming surplus at N. Withdraw the existing resident from each selected worker. **On every preparation**, before the final measuring window, give each of the ten workers one registered grant. Let the workers finish, count every exterior payment in the same intake, then close it with the usual pilots. No observer receives the vacancy label. At each end of either measuring window all ten workers have one resident.

Immediately after the ten grants even a previously empty worker has at least one unit. Every subsequent issue leaves its payer at least one. Clearing terminates: otherwise some worker would issue infinitely often through every one of its doors, hence along a path to an exterior catcher, which finite stock cannot support. Thus the final stable holding at each worker is exactly one. The previous exhaustive door decoder applies. The additional known admissions contribute the sum of the ten prices in each column, **660** for each receiver. Subtract this from the original income formula. The argument covers arbitrary finite admissible additions and withdrawals at the two enrolled sites during intake, provided the initial measuring window starts with full reserves, the ten known grants are supplied after the final withdrawal, the exterior is kept closed and there is enough record space. Unknown inputs at other sites retain the ambiguity below.

| Withdrawal before the ten grants | Corrected income at 33360898 | Corrected income at 33363999 | Net (P,Y) |
| --- | ---: | ---: | --- |
| None | 0 | 0 | (0,0) |
| Resident of P | −41 | −19 | (−1,0) |
| Resident of Y | −91 | −14 | (0,−1) |
| Both residents | −132 | −33 | (−1,−1) |

All four preparations were taken on width 5 with positive circulation and width 6 with negative circulation. The original 72 trials use their original funding protocol. A finite graph control starts with ready doors (2,0,2,2,2,1,0,0,0,0) in the listed worker order, runs the 386-question opening and then removes P’s resident. Without the ten-grant refill the second receiver’s next 384-mark word has no entry in the full-resident decoder. [Eight native trials](vacancies.json.gz) · [Receipt audit and acquisition](vacancies.py)

### A paid counterexample outside the menu

Before entry, compare three P grants against one at 33363974 and one at Y. Both readers report (3, 0) on both preparations. P can spend the three grants on one complete turn. It pays precisely those two workers and the passive N (33358336), returning its door to its initial setting. N records one extra payment from P. No other change reaches the two readers. Their two complete books really do agree.

The result identifies an input on a restricted menu. A granted replacement still reproduces the signal. No measurement here couples the moving surplus to an electric field, establishes its species or times it in proper units.

Run `python3 -IBS vacancies.py` to check the eight additional exposures. Use the law’s NumPy environment with `python -IB vacancies.py --acquire` to repeat the native acquisition.

A [third local listener](third_listener/README.md) separates three P deposits from one each at B and Y. An [eleven-admission comparison](electric_comparison/README.md) isolates the two outlet readings that would distinguish a whole charge from a half under an independent electric calibration. [Four-frame replay](replay.json)
