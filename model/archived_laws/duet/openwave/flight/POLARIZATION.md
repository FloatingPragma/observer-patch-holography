# Can the recipients detect the incoming polarization?

**Three payment probabilities recover three coordinates of the
incoming doublet.** They predict a fourth probability at another
group, even with both terminal tags hidden. Keeping only the
winner's name loses the signal on these first questions. With
[intervening free transfers](RACE.md) even the final split can
change. A single classical record at the
meeting suffices to explain how the launch affects the later
payments.

[Calculation](polarization.py) · [All tables](polarization.json) ·
[When the payment starts](TRIGGER.md) · [Earlier two-axis test](../POLARIZATION.md)

## 2a · Who hears what?

On [Duet L0](../../SPEC.md) put a double at 0, a vacancy at 13,
singles elsewhere and 17 reserve halves everywhere. Start with
blank edges and upper hands $e_4$ except for a chosen upper
superposition $a e_3+b e_4$ at 0. Make these preparations on copies.

1. Move 0→1→2 and 13→18→8→3. On each new single require work 3
   and phase tag 4. These answers read the other hand.
2. Hold the double at 2 on three successful comparisons. In
   each word below a zero chooses neighbour 1 and a one chooses
   neighbour 9.
3. Cancel at 2–3 with the last digit as the setting. Keep both ready
   and **sum every work and phase answer**. The faces were stable,
   the shared edge was blank and both meeting homes are two contacts
   from 0. One later face payment is certain up to a null event.

Each indicated question needs all participants ready. The double
counts six ready ticks through the meeting, the vacancy four.
Use a supplied end of preparation on each participant's list.
The probability of the indicated exact word with no intervening
opportunity is $10^{-21.16}$ to $10^{-21.11}$ under free proposals.
Within one word the weights agree across input hands. Different
words can have different weights because the hold partners have
different prices. These are conditional calculations on a small
instrument. There is no sample of these rare words.

After the preparation release the original lottery. The two
eligible groups are 0,1,2,3,4 on face 0 and 2,3,8,9,18 on face 7.
At each group ask whether the first local question on **all five**
lists is their shared face question. On a match the reading is
one if it pays anyone, zero for a refusal. Keep refusals in the
denominator. Unrelated questions can intervene. Each match
probability is $25/450=1/18$ from the [proposal weights](../face_signal/rates.py)
touching any of the five homes. Multiplying by this exposure gives
the probability per release, scoring unmatched histories zero.
No conversion from the local first question to elapsed time is used.

## Predict the fourth setting

Write $v=(|a|^2-|b|^2,2\operatorname{Re}(\bar a b),
2\operatorname{Im}(\bar a b))$. At each setting calibrate the offset
as the average of the two sharp inputs. Use the sharp $e_3$ input
and the equal superpositions with upper multipliers $1,i$ to get
the three columns of the response by subtracting that offset.
The readiness filters on the travelling upper hand are scalar.
Preparation weights are independent of $v$, so the conditional
reading is affine in $v$.

Invert the first three rows on face 0. Predict the last row on
face 7 from that vector. The reader sees payment probabilities
only. Here are the five checks with no new fit.

| Input, normalized | 0000 | 0110 | 1001 | Predicted 1111 | Native 1111 |
| --- | ---: | ---: | ---: | ---: | ---: |
| $e_3-e_4$ | .171152 | .179106 | .174171 | .181205 | .181205 |
| $e_3-i e_4$ | .176593 | .182390 | .172596 | .179360 | .179360 |
| $e_3+(3+4i)e_4/5$ | .182882 | .173471 | .179625 | .169994 | .169994 |
| $e_3+2i e_4$ | .179742 | .177311 | .182049 | .174842 | .174842 |
| Equal incoherent mixture | .177853 | .177853 | .175919 | .175919 | .175919 |

The third row recovers $(0,.6,.8)$. The smallest singular value is
.004211. With calibration fixed and errors bounded by $\epsilon$
on the three inputs, the vector error is at most
$\sqrt3\epsilon/.004210$ and the fourth probability error at most
$1.425\epsilon$. Good prediction of another weak contrast can
coexist with poor resolution of the original vector.

## 1 · Why the two winners give the same information

Home 3 receives the double's hand, 2 the vacancy's hand. The upper
turns predict a probability $q_h$ of terminal tag 4. Otherwise tag
0 or 3 gives equal populations on scores zero and $\gamma$.
The next ready probability at price label $r_h$ is

$$
 p_h=e^{-\beta r_h/2}\frac{(1+q_h)e^{\beta\gamma}+1-q_h}{2}.
$$

The two incoming hands occupy only the upper block. The strict sign
there is common, so the terminal measurements factor on these
inputs. Each group has the same two meeting homes. Each has three
other upper hands with prices 16,16,17 in halves. Either approval
probability is therefore $p_2p_3\exp[\beta(3\gamma-49/2)]$. This
calculation agrees with the native instrument within $2\,10^{-12}$
on all 32 pure settings. In 0000 the plus and minus superpositions
give .184554 and .171152 despite identical initial intensities.

The matches exclude one another because they share two homes.
Conditional on either **fresh payment** the face 7 share is exactly
one half for every polarization. This statement concerns the
specified first questions only. As a sensitivity control put the
untouched hand at 4 on the ground score instead. In 0000 on the
plus input, the two probabilities become .156697 and .184554.
The share at 7 becomes .540816. The instrument can detect this
asymmetry of the receivers.

**2b · Scope for OW-04, OW-06, OW-08 and OW-29.** This links a
transported internal orientation to a time-resolved response of
the payment detector. Once the terminal tag class is known, it
screens the payment from the launch polarization at fixed setting.
Neither a physical spin axis nor outgoing polarization of a
propagating wave has been identified. Duet remains a candidate.

Run from the repository root with
~~~sh
python -B -m model.candidate_laws.duet.openwave.flight.polarization
~~~
