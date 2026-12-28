# Can a real charge be recovered from every new payment?

**On the prepared Level 202 instrument there is a direct equality at dose three.** Pay three grants at 32676866, or one grant at each of its three neighbours. Every new compact book after clearance agrees across the sphere. The first preparation gave each neighbour one additional credit before clearance. The same experiment works at 33358336, which carries the opposite weight in the [three-valued reading](README.md).

A real charge proportional to the three-valued source assignments would differ by three charge units between the arms. The matched *future* payment experiment therefore excludes that calibration. A reader who keeps absolute dates has other evidence available.

## The clock control

Start from the same parked guides and apparatus as the three single flights. For each dose $n=1,2,3$, give $n$ units to the donor in one arm. In the other, place one at each of the first $n$ neighbours in its payment order. All six enrolled neighbours have ternary weight zero. Wait for clearance, make the original challenge at 33358363, clear again, then probe the same 85 stations. Compare every new ordered issue and receipt after the challenge, including the books of all stations reached by the queries. Compare absolute credits from the earlier part of the run separately. [Plan](PLAN.md#can-one-real-charge-per-grant-explain-every-future-payment) · [32 native histories](turn.json.gz) · [Independent counts](turn.json)

| Donor | Neighbours in payment order | Different probe books at one grant | At two | At three | At three with a source mark |
| --- | --- | ---: | ---: | ---: | ---: |
| 32676866 | 32670725, 32676889, 32676871 | 24 / 25 | 46 / 45 | 0 / 0 | 103 / 103 |
| 33358336 | 32670721, 33363969, 33358343 | 32 / 31 | 36 / 35 | 0 / 0 | 9 / 9 |

The pairs give ascending and descending receiver priority. In every unmarked three-grant comparison, delete exactly the donor's three initial issues and each neighbour's one initial receipt. The remaining words in the two arms then agree at **every** station. Each neighbour still counts one more credit in the direct donor arm. In the marked control retain the native source bit at the donor in *both* openings. The task and probe books distinguish what paid admission transmitted. Removing label bits makes the routes agree again.

## Why the complete future comparison follows

Each donor starts with one resident and is the only eligible lane-0 payer. Its three additional units fund one payment per door. The hand returns to its original position and the stock to one. In the neighbour arm the first lane-0 service is quiet. Each neighbour now has exactly the same two units, on lane 1, in either arm. There is an eligible neighbour so the quiet half cannot end the run. With unmarked donors there is no new payload. The donor and receivers lie away from the two distinguished reference clocks. Subsequent ordinary issues and ordered receipts therefore agree by induction. The initial difference in credits and issue ordinals remains. Once cleared, both runs can accept any identical future preparation whose decisions use only the new words. The same responses follow. This argument concerns ordinary payments, their sides and fresh labels. Looking back at the absolute clocks or controlling later grants with the old journal enlarges the experiment. [Native service](../../../service.c)

For any observer score with a fixed additive grant increment $a_u$ recoverable from those responses, the test forces

$$3a_u=a_{v_1}+a_{v_2}+a_{v_3}.$$

This does **not** require a sum of local stock and hand functions. With a common neutral calibration for all three neighbours it forces that same real increment at the donor. The assumption concerning their electric calibration is open. Over residues modulo three the equation permits the measured nonzero difference at one grant.

## What an observer can recover from the dates

Giving an observer the absolute date of its next issue changes the result. This is an analysis of the archived words from the 508 exposures. The instrument hides every earlier word and grant list. At the first new issue of each reporting station it releases three numbers.

* \(r\) is the one-based entry number in the station's whole book.
* \(c\) is the station's credit at this issue, measured from its opening.
* \(m\) counts receipts after the local probe grant and before the issue. Identifying the grant boundary is part of the apparatus.

Before the probe this station issued \(r-1-c\) payments and received \(c-m\). Each reporting station opens and clears with one unit. Local balance therefore gives the **entire earlier funding at this station** as

\[
G=(r-1-c)-(c-m)=r-1-2c+m.
\]

At 32670725 the first new issue in the three-grant comparison with 32676866 has dates \((5,3,2)\) after the donor pays and \((4,2,2)\) when the neighbours are funded directly. Those dates give 0 and 1 respectively. The donor's dates \((4,0,0)\) and \((1,0,0)\) give 3 and 0. Its fresh probe words alone agree.

All 43,180 local comparisons match the withheld counts, including 1,012 nonzero readings from one through sixteen. Replacing absolute dates by positions within the probe loses every nonzero reading. Leaving out the \(m\) correction gives 13,948 errors. Even an arbitrary table keyed by station and just two of the three numbers has collisions. Removing \(r\), \(c\) or \(m\) gives 72, 62 or 15 ambiguous inputs respectively. For instance, 32670725 at entry 4 and credit 2 has funding zero when one receipt preceded its probe issue and one when two preceded it. Reading the entry and credit directly at the grant boundary would also suffice. [Absolute dates](dates.json.gz) · [Withheld scores and collisions](dates.json) · [Rebuild and score](dates.py)

Thus even exact whole-number readings with opposite signs can be produced by weighting the recovered grants at two donors with opposite coefficients. Any other pair of coefficients works too. The measurement reconstructs what entered the apparatus at each reporting site. Choosing the electric response of a moving particle requires an independent interaction.

## A finite bound for arbitrary joint detectors

Take any repeatable cleared preparation and two grant sites. Fix a total of $M$ units. Grant $i$ at the first and $M-i$ at the second, with all $M+1$ choices admitted. Suppose at most $M$ different responses are possible. The response can be the result of a joint survey or the set of answers to every allowed future interrogation. It can include the common total. A real score of that response that always equals

$$B+i a+(M-i)b$$

has $a=b$. Two different choices give the same response, so their score difference $(i-j)(a-b)$ vanishes. [Lean proof of the counting step](Charge.lean) · [Real site-additive classification](CLASSIFICATION.md)

For a fixed finite chart with $N$ working registers, after clearance every working stock is zero or one and every hand has three possibilities. Hence at most $6^N$ different complete future **unlabelled payment responses** are possible if the next intervention starts at a fixed service phase. On a fully parked opening the bound is $3^N$. The order, sides and counts of all further payments are determined by these stocks and hands, the fixed chart, the priorities and the interventions. The same bound holds for adaptive interrogation based solely on those new readings. It need not hold for clock reports, pages and old entries. A detector may use an arbitrary function of all new payments. No spatial additivity of the detector or finite bound on the number of queries is needed.

At $M=6^N$ this proves equality of any two constant real donor increments on the mathematical law admitting all those loads and clearances. Cleared sequential single grants suffice. Each ends at a vacancy or a collector, since infinite service on the finite chart would send infinitely many units along a path to a collector. This large bound is a theorem domain, far beyond native integer capacity. The 32 histories establish the displayed local relation at three grants within capacity. Neither result excludes an electric response at a restricted range of doses, a moving composite with independent field readings or a measurement using retained history.

From this directory run `python3 -B turn.py` to reacquire both physical collars and `python3 -I -S -B read_turn.py` to check all three doses, terminal payments, credit offsets and marked controls. Run `python3 -I -S -B dates.py` to reconstruct all first-issue dates and compare the predictions with the withheld grant lists.
