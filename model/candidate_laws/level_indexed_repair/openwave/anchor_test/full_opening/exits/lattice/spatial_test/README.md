# Two observers see opposite interference signs

**2a and 2b · OW-03/30.** Observers 5 and 11 count receipts on their own books. At the same harmonic the two sources reinforce each other at 5 and partially cancel at 11. This survives shifting the origin of either book. Both signs persist when each switches to a clock counting payments from 0. One additive signal with a fixed response at each station cannot give these readings. Classical routing can.

## A test on two books

Use the [local intervention](../../rhythm/frequency/local/README.md) on complete Level 0 opening 1744. Load 1 first and 0 when its new receipts reach two. A and B are the optional unit grants at 34 and 37. Give 32 two units when its receipts reach $54+6k$. Use each archive's own threshold shift $k$ and loads. Count issues and receipts from release. The apparatus includes these admissions and the reading windows.

Set $n=15+k$. At each of 5 and 11 count receipts in the 15 gaps starting at issue $15n+1$. Each station records 15 receipts in total regardless of the inputs. Take the squared magnitude $P$ of the third Fourier coefficient, using the sum without dividing by 15. This reads the order of receipts at one turn per five issues. A rotation of either window, even one chosen separately per trial, leaves its power unchanged within the repeating stretch. The next two windows repeat the signed count sequence exactly.

| Grants | $2P$ at 5 | $2P$ at 11 | Later gaps at 25 | Pulse offsets at 18 |
|---|---:|---:|---|---|
| Neither | $35-\sqrt5$ | $20-6\sqrt5$ | 011201112 | None |
| A | $15+5\sqrt5$ | $20-6\sqrt5$ | 020201112 | 7 |
| B | $40-16\sqrt5$ | $60-10\sqrt5$ | 011300112 | 1 |
| Both | $15+5\sqrt5$ | $50-20\sqrt5$ | 020300112 | 1 and 7 |

Either book alone leaves a tie. Together they predict all nine receipt counts beginning at issue $9(n+3)+1$ of 25 and every pulse from issue count $t=12(n+3)$ to $t+11$ at 18. Use the [existing detector at 18](../../rhythm/frequency/README.md#what-18-measures). In each trial both measurements precede both later windows by paths of actual payments and local postings. The observers compare records afterwards. No extra forecast messages are assumed.

## Which explanation fails?

Form $I=P_{AB}+P_{\varnothing}-P_A-P_B$. From the table, $2I_5=-5+15\sqrt5$ and $2I_{11}=-10-10\sqrt5$. Suppose one complex signal at this frequency has additive source contributions $a,b$ and each receiver applies a fixed linear response $g_v$ with a fixed background $h_v$. Its power on settings $s,t$ in $\{0,1\}$ is

$$P_v(s,t)=|h_v+g_v(sa+tb)|^2.$$

Then $I_v=2|g_v|^2\operatorname{Re}(a\overline b)$. Those signs cannot differ. This allows any overall phase for each trial at each receiver. Different gains for each source at the same receiver, nonlinear response or mixing of frequencies can evade the test.

**Match the clock payments too.** At 5 and 11 count local issues in the seven gaps starting at receipt $7n+1$ from 0. Both now count 15 issues over seven intervals. Their starting payments are issues $21n+3$ and $21n+2$ at 0 respectively, then every third issue there. At the third harmonic $\theta=6\pi/7$, the mixed powers are

$$I_5=8\cos(2\theta)(1-\cos\theta)>0,\qquad I_{11}=2(\cos(3\theta)-\cos(2\theta))<0.$$

These follow from the circular correlation differences at lags 0 through 3, respectively $(0,-2,4,-2)$ and $(0,0,-1,1)$. The checker represents each power by those four correlations before differencing. They encode exactly one power here. A difference giving zero power would give a degree-six polynomial vanishing at a primitive seventh root of unity, hence a multiple of $1+z+\cdots+z^6$. At 1 the difference vanishes too because both totals are 15. The multiple is zero. The two powers separate the four settings again. The third neighbour of 0, observer 3, records no change on either clock.

As a separate sign check at 11, write $z=\exp(i\theta)$. Subtract the blank from the two single-source records. Their Fourier sums are $z^6-1$ and $z^2-z^3$. Twice the real part of the first times the conjugate of the second gives $2(\cos 3\theta-\cos 2\theta)<0$, since $\cos 3\theta=\cos(4\pi/7)<0<\cos(2\pi/7)=\cos 2\theta$.

**With the recorded origins kept**, the response has rank two at every nonconstant harmonic on either clock. Form two columns from A and B after subtracting blank, with rows 5 and 11. Replace each count sequence by the polynomial whose ascending coefficients are its counts. The checker takes the determinant modulo $z^N-1$ and divides it separately by each nontrivial cyclotomic factor. For $N=15$ the remainders modulo $\Phi_3,\Phi_5,\Phi_{15}$ have respective constant terms $-27,10,6$. For $N=7$ the remainder modulo $\Phi_7$ starts with 3. None vanishes, proving the claim by irreducibility. This stronger statement uses alignment across preparations. The mixed power signs above require no such alignment.

## Transfer and controls

This is retrospective. The checker builds the paired **count sequences** by adding A and B and subtracting the blank on three ordinary-priority trials with reserves of 300 each and donor thresholds 12. It then computes powers. Adding powers instead would discard the measured interference. The pulse offsets use the earlier calibration. The choice of harmonic and stations was informed by the archive.

* The readings agree on **532 records** with two grants at 32, including 294 with both donors. This includes the three calibration trials. The [100](../../rhythm/frequency/local/start.json.gz), [288](../../rhythm/frequency/local/both.json.gz), [96](../../rhythm/frequency/local/control.json.gz) and [48](../../rhythm/frequency/local/records.json.gz) checks include both priorities and repeated preparations. They are deterministic comparisons.
* In the next block the same forecasts still agree on 492. In the 40 at $k=18$ with 240 at 1, observer 25's next nine counts differ. In 38 of those 40 the pulse forecast also fails. The two remaining blanks stay quiet. Thus the two powers alone cannot predict how long the signal lasts.
* On the other 96 [setting controls](../../rhythm/frequency/local/records.json.gz), with zero or one unit at 32, the word at 5 changes and 11's stays fixed. In 72 cases neither clock gives a matching pair of powers. **In 24 A-only trials with one unit at 32 both clocks classify the trial as blank, yet 18 records the pulse at offset 7.**

Run `python3 -IBS read.py` here for the archive hashes, contact matches, exact powers and forecasts. The two stations have separate records and share a supply. No separation in length units, propagation speed, physical duration or matter dispersion has been established. This test distinguishes the stated single-signal account from a response that depends on the pair of source and receiver. It supplies no conclusion about quantum coherence.
