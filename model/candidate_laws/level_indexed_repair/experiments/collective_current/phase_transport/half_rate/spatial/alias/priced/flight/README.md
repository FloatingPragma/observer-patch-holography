# The count of shorter returns matches both work bills

**2a and 2b · OW-03, OW-30.** The shortest closed chain of paid contacts across a survey arm takes ten transfers when the first signs disagree and twelve when they agree. Counting the ten-transfer arms gives the same integer as either work bill after subtraction. If **each** transfer is a physical signal limited by the proposed wave speed and the work ruler extends to its endpoints, both speed predictions fail. With only the three surveyed lengths, this exclusion disappears.

[Replay](read.py) · [Free books](../../../../independent_time/books.json.gz) · [Purchases](../../capital/extended/forecast/transfer/balance/ten/README.md) · [Wave fit](../README.md) · [Passive fit](../PASSIVE.md)

## A return across each arm

Use the first twelve intakes at each of 52 stations, bounded Level 202, the eight first/opposite launches and both scans. Read the free continuation separately from the purchases. Start after any intake at either end of an arm, follow a payment to its receipt and take any payment in the burst immediately following that intake. Match direction, ordinal and payload. Require a visit to the other end and a return to the starting reader. Search by increasing number of transfers.

| First companion signs | Starting end for the shortest chain found | Payments | Intake gaps at that reader | Cases |
|---|---|---:|---:|---:|
| Equal | Left end of the arm | 12 | 6 | 16 |
| Different | Right end of the arm | 10 | 5 | 16 |

The readers in order are 65266, 65180 and 64128. For instance, a mismatch on the first arm gives

```
65180 → 65183 → 65178 → 65163 → 65252 → 65277 → 65266 → 65173 → 65178 → 65183 → 65180
```

Reverse the selected chain at the same starting intake. The reverse fails immediately for equal signs and after two transfers for different signs. Both directions of every internal contact occur somewhere in each book set. The constraint is the order. The count of shorter arms equals $J-66=W-8$ on each preparation. On the blank the shortest chains take 16 transfers on both arms. This retrospective check counts repeated scans and uses no scheduler time.

## When the returns limit a speed

Use the [blank timing hypothesis](../../dates/README.md), with $T=4q$. The two dates at the **same reader** are $mq$ apart for a chain of $m$ transfers. Station offsets and conversion to seconds cancel. The timing paths still certify 28 of 32 intervals after withholding the selected transfers from the trial clock graph and 24 after withholding every use of their directions. The others use the fuller comparison.

Suppose the elapsed times in this calibration allow a common speed limit $c$ on the selected transfers, traversing lengths at least $\ell_e$ in a stationary geometry. Handling can take any nonnegative time. Adding the bounds along the chain gives

$$cT\ \ge\ \frac4m\sum_e\ell_e.$$

No upper bound on a wait is needed. Multiple payers can fund one burst. The matched records establish ordered contacts, without identifying one conserved unit or a propagating matter mode.

* **Use just the surveyed endpoints.** Crossing an arm of length $d$ and coming back costs at least $2d$. The ten-transfer bound $cT\ge 8d/10$ is about 0.914. Both 1.833 and 3.175 exceed it.
* **Apply the limiting work ruler to each contact.** Every selected chain gives **$cT>3.22$**, above both brackets. This extra hypothesis concerns local flight lengths. It does not follow from the measurements of the three reader pairs.

## A test on one contact alone

At 65180, take intake 1 if the companion 65183 paid, otherwise intake 3. Repeat four and eight intakes later. Each time 65180 pays 65183 and receives a payment back at the next intake. The relay has three payers and pays three neighbours. In all 48 comparisons the clock gives $2q$ with **both directions** of this contact withheld from the trial timing graph. Just this one extra length, under the same speed hypothesis, requires **$cT>3.231$**. At 64128 via 65153 the same test gives **$cT>3.221$**. The first return at 65180 through its other neighbour 65171 gives **$cT>3.225$**.

## How the local lengths are bounded

The [full-screen work proof](../../../../work_ruler/full_screen/PROOF.md) gives the limiting squared length of a pair as $d^\top L^{-1}d$ for the unit difference vector $d$ and grounded contact Laplacian $L$. Here the 132 directed internal contacts all occur in the records. The checker matches the three doors at each station to the full-screen roster. Starting at zero, repeat $\phi\gets(d+A\phi)/3$ on those 52 stations 32 times, where $A$ sums working neighbours and $\phi$ is zero outside. Completing the square gives

$$\ell^2\ge 2d^\top\phi-\phi^\top L\phi.$$

This bound works at any iteration. The replay rounds the square root down to units of $10^{-5}$ using integers. These are implications of the work theorem, without new purchases at the intermediate stations. Neither an upper speed limit nor the identification of the wave speed with a bound on these payments is measured. Run `python3 -IBS read.py` here.
