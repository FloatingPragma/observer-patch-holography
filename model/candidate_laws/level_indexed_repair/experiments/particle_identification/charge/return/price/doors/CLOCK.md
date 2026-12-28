# The meter can correct for a returning payment

**At each new issue, count the grants to meter 32674353 plus the credits it has received since the extraction began.** On the first new issue to each door, this sum predicts the minimum batch of grants that would pay that recipient at the next service from the same opening. It worked for **270 of 270** door comparisons. Counting grants alone missed 84. Reading the meter's clock at final clearance instead of at the issue missed 252.

For example, after a scientific A return the meter needs just two serial grants to pay all three recipients. B, the second recipient, pays back once before the third issue. The meter thus reads $2+1=3$ for the last task. After a scientific B return its reading is $3+0=3$. In both cases the independent recipient 32676936 reports no new direct payment at batch doses zero through two, and a new direct payment at dose three. [Cases and timing controls](README.md)

## Why it works

Start from clearance with $s=0$ or $1$ at the meter. Supply one grant there at a time and allow each to clear. A single grant can start at most one moving excess. Each payment either fills a vacancy, ends at a collector or leaves exactly one excess at its payee. By induction, whenever the meter pays it holds exactly one unit immediately after that payment. Let $g$ count new grants to the meter, $r$ its new receipts up to that issue and $k$ its number of new issues. The measured balance obeys

$$s+g+r-k=1.$$

Thus $g+r=k+1-s$. For $k=1,2,3$ the right side is exactly the threshold at a **single service** of the original meter. Its three-door limit permits all three issues, and the alternating lanes exclude returns during that service. Later serial issues still obey the balance, though no single service can issue more than three. [Service and local clock](../../../../../../RULE.md#1--substrate-and-local-transition)

The [reader](clock.py) uses only serial grant admissions and the meter's new bytes to predict the price. It then opens the three recipients' separate batch books and checks the first successful dose at each. All 456 serial issues, including repeats, agree with the sequence fixed by the first. The 90 serial extractions are 30 recovered banks at three external clock cuts, with repeated controls. These are exact comparisons on this menu. The correction counts all local inputs, including a recirculated unit. A returned credit advances the meter's clock without creating a new independent unit of work. No conversion from time to energy follows.

Run `python3 -IBS clock.py` here after the [receipt verification](score.py).
