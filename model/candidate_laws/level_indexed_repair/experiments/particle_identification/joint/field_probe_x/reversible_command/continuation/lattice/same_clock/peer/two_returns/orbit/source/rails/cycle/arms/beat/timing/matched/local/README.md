# M and C1 repeat a comparison on separate local clocks

**2a and 2b · Level 2 and bounded Level 202.** M places a unit just before or just after paying a collector. C1 tests the timing using its own seventh payment. With one test unit H sees **10 or 01**, one return either way. Zero or two test units hide the distinction from H. Both instructions repeat on the same release, even when the choices change each time.

[Books and stopped payments](local.json.gz) · [Native acquisition](acquire.py) · [Independent check](check.py)

## What runs the experiment

Use the [eleven stations](../../../README.md) with both door orientations two. P is 0. H is 33 on Level 2 or 3 on the patch. Each opens with 1,024 extra units. H pays P and the heads of two branches, C and D. Along C the stations are C1, M and C3. C1 and M each pay in cyclic order toward H, to a collector and away from H. C3's last two doors go to collectors.

Starting at $i=0$, use two separate local instructions. Each admission follows the completed local service containing the named entry.

* **Source M** admits one unit at receipt $2+8i$ (early) or issue $2+9i$ (late).
* **Detector C1** admits $g=0,1,2$ units at issue $7+21i$.

Both use their own list of choices. Neither consults the other’s entries or a date at H. The laboratory supplies the lists and the units. At the first probe C1’s entire ordinary book agrees across the six settings for each placement and priority. On separate copies, try paying at each station alone until refusal. In the paired fixed runs the job counts agree at all eleven stations at every tested cut. Only M’s payment differs. Its single job goes to C1 early or C3 late.

## Why the instructions stay together

H calls the payments to P purchases. In group $j$ count C1’s reply after purchase $j$ and before the next. Just after the fifth purchase C1, M and C3 can pay **1, 0, 0** jobs. Their next doors are numbered **2, 1, 0** with door zero pointing back. Call this purchase $s$.

C1 pays M. Early funding lets M pay the collector and C3 together. Late funding follows the collector payment. C1 now pays H. In the early case C3 pays M back. In both cases M has one job left at the probe. On the next service M pays C1 early or C3 late. Together with H’s regular payment C1 now has $1+g+k$ jobs, where $k=1$ for a ticket to C1 and zero otherwise. Its next three doors are collector, M and H. The third job reaches H exactly when $g+k$ is at least two.

| Test units | Timing | C1 replies from group $s$ | Purchases | H’s two replies at $s+2,s+3$ |
|---:|---|---|---:|---|
| 0 | either | 010100100101001001 | 18 | 01 |
| 1 | early | 01100100101001001 | 17 | 10 |
| 1 | late | 01010100101001001 | 17 | 01 |
| 2 | either | 0110100101001001 | 16 | 10 |

The short enumeration in `block` checks all six cases from that opening. After $18-g$ purchases the same jobs and doors recur. C1, M and C3 have paid 21, 9 and 3 times. M has received eight times. Thus both observers reach the next trial on their own counters. Induction permits arbitrary concatenation while H continues full purchases. Every block has seven replies. Their spacing can change without changing the total or the period for fixed $g$.

**How P finds the cycle.** P reads H’s credit $r_j$ on its $j$th direct receipt from H. D repeats the same eight answers as P’s local B branch. With B reply $b_j$, P gets C1's bit as $r_{j+1}-r_j-1-b_j$. H checks this against its own intake. At a known start six bits identify the row of the table and five can fail. Without a shared origin, **14 consecutive bits** decide whether their first group starts a block. Thirteen can fail. The check compares every prefix with every interior start across every possible next block. It also tests the decoder on the measured strips.

## The same comparison predicts a report and available work

Let $q$ be the earlier of the two reply bits. From the first eight B replies on the [unperturbed release](../../../free.json.gz), repeat B to predict

$$
r_{s+3}=r_s+3+\sum_{j=s}^{s+2} b_j+1+q,
\qquad W_H=1024+r_{s+3}-3(s+2).
$$

$W_H$ is the number of further paid jobs H can perform alone after that intake. Check it by paying to refusal on a stopped copy. One intake later replace the branch count $1+q$ by 2, include the next B and P returns and subtract three more jobs. In the first one-unit trial P sees H date **15 or 14** at direct receipt 8. H pays **1,018 or 1,017** jobs. One intake later both pay **1,016**.

**What P and M can date.** Register P with M on copies with identical ordinary books. After the common M date $8i+1$ on direct H receipt $s+2$, predict the first newer M date reaching P. Inspect M's reverse book to see which P date accompanied that particular receipt at M. Write $u_j$ for P’s receipt count when it issues to H the $j$th time.

| Test | Timing | P hears M on H receipt | M date minus $8i$ | P date heard by M |
|---:|---|---|---:|---|
| 0 | either | $s+4$ | 3 | $u_s$ |
| 1 | early | $s+3$ | 3 | $u_s$ |
| 1 | late | $s+4$ | 4 | $u_{s+2}$ |
| 2 | early | $s+3$ | 3 | $u_s$ |
| 2 | late | $s+5$ | 4 | $u_{s+2}$ |

P counts its intervening receipts by repeating the opening A and B answers and including those ahead of H on the last intake. For example the first one-unit early return spans six receipts at P. Late it spans four on Level 2 and three or five on the patch, depending on priority. **The two returns refer to different departures.** The intervals include handling and waiting.

Without tests, P’s complete incoming marks agree on every one of the five separate registrations across 24 early versus 24 late grants. Yet M reads $u_{s+2}$ or $u_{s+3}$ on receipt $8i+4$. P skips every such M date. In the first trial M hears P12 or P13, while P’s first report past M4 jumps from M3 to M6 at P27 either way. C1’s completed ordinary book also distinguishes the two schedules.

## Scope and replay

Run `python3 -IBS check.py`. Use `python3 -IBu acquire.py` with NumPy and a C compiler for a native repeat. Both placements, both priorities and both traversals agree on the tests. Each panel has six 24-trial fixed runs and two 37-trial strings covering every ordered pair of settings. This gives **872 trials**, including 296 mixed, 1,744 stopped H readings and 96 cuts at all eleven stations. Copies and overlapping observations are counted as checks of the same protocol.

The six cases admit a classical explanation using the next payee at M. A passive P and H description alone loses a distinction needed for the intervention. Equal reply counts do not supply a probability distribution over alternatives. The apparatus changes the period when it changes the probe. These records predict a funded cadence, a report interval and spendable jobs. They leave quantum phase, free oscillation, proper time and the conversion from jobs to physical energy open.
