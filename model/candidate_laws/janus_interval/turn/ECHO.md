# Can the passive clock time its own signal?

**The signal gets through, but using it changes the clock.** The receivers distinguish all three waits. At home 43 a previously steady three turns per mark falls to zero between two shared marks. Even after separating the final detector action, the only additive calibration of these four local counts that preserves all the passive intervals counts records uniformly.

This is the [fixed-question variant](README.md) of Janus Interval. Janus is the reference candidate and the final law is open. The result concerns one way of using these actions as a clock. It leaves independent proper duration and range open.

[Plan](ECHO_PLAN.md) · [Experiment](echo.py) · [Readings](echo.json) · [Calibration check](test_echo.py)

## 1 · What is independent of the opening?

Write $z_t=x+y_t$ over the binary field, where $x$ is the opening and $y_t$ is the change from it. Let $D$ take differences across contacts and $D^*$ sum the incident bits, so $L=D^*D$. Write $b_{t+1}$ for pulses applied after the contact decisions. Reversing the first pole changes the product bit without changing the angular verdict. The [contact rule](../tail/README.md) gives

$$
y_{t+1}=y_{t-1}+Lx+Ly_t+D^*c_t+b_{t+1}.
$$

The correction $c_t$ tests for alternating disagreement on the three older words. Adding a fixed bit to all three leaves alternation unchanged. Thus $c_t$ uses only earlier $Dy$. Starting at zero, two launches with the same $Lx$ have identical $y$ whenever pulses depend only on earlier relative products and identical local instructions. This holds for adaptive returns as well. The integer number of reversals need not agree.

Use the [first and third preparations](TRANSFER.md) on eighty homes. Both have $Lx$ equal to one everywhere. Without a pulse all homes change together, so every contact keeps its opening disagreement. Reversing the product at a lone sender in reply one complements all three of its disagreements on the next comparison. The older corrections still vanish. **The sender's first two counts sum to three**, even if the passive counts were three and three.

## 2a · Detecting the return

Homes 43 and 45 take turns sending. Each keeps a silent calibration with its own pulse but no return. Its products relative to opening read 000111011101. The other end tests each direct report against that neighbour's expected passive sequence 0110 repeated. At local reply three the first departure prompts a reversal then, one reply later or two replies later. In the silent arm the receiver does nothing.

The sender detects a departure from its stored calibration at reply five, six or seven respectively. There is none in the silent arm. The two calibrations and 64 test runs use the reserved settings. Relative products agree across the two launches at every home. The questions agree across all sixteen settings at each test seed. Changing the direction or wait starts a fresh settlement.

In 96 further prompt trials at 43 on the third opening the [angular test](README.md#an-independent-response-at-fixed-request) at reply two excludes turns 1, 2, 3 and 4 respectively 2, 9, 5 and 6 times. It never excludes zero. The turn is fixed by the preparation. Complete extra revolutions would be invisible, but the specified three contacts allow at most three steps. A separate count from the preceding products gives zero every time.

## 2b · Separating reception and readout

The [common messages from 42](TRANSFER.md#2b--which-events-are-shared) give twelve shared marks on each settlement. In the third preparation at sender 43 the first five prompt counts are 3, 0, 3, 3, 1. Its rotation count stays fixed from mark one to mark two. In the first preparation the counts are 1, 2, 1, 1, 3.

Start just after sending. The planned detector counts through the reply that changes the sender's product. As an additional check use the first difference in the **incoming** relative products from the silent calibration, before the sender acts. The two tests select the same local position in every arm. Each entry below gives actions before readout followed by actions including readout.

| Sender and preparation | Prompt | Wait one | Wait two |
| --- | ---: | ---: | ---: |
| 43, first | 4 / 7 | 6 / 6 | 7 / 10 |
| 43, third | 6 / 7 | 6 / 8 | 9 / 10 |
| 45, either | 4 / 5 | 6 / 8 | 9 / 10 |

At 43 in the first preparation including readout makes a later response look shorter. That reversal disappears on arrival. The effect of sending remains.

**Can a different weight for each count fix this?** Suppose the action count $j$ contributes $w_j$ at each local reply, identically in all arms. Ask that each interval from transmission up to reception have its passive value on the same local marks. This is a test of noninterference, not an assumption about the speed of light.

* At 43 in the first prompt trial the intervening counts are 2,1,1 instead of three ones. Hence $w_2=w_1$.
* In the third prompt trial they are 0,3,3 instead of three threes. Hence $w_0=w_3$.
* At 45 with two replies of waiting they are 2,1,1,2,3 instead of five ones. Hence $w_3=w_1$.

Constant weights suffice, so the constraint is sharp. The test also checks rank three using all twelve returned intervals. The result excludes even signed nonconstant weights of this form. It leaves open a clock with memory, an independent signal channel and a physical disturbance of the clock. An echo measured by this apparatus alone cannot distinguish them.

For the [replay](README.md#replay) the Python trials check every delivery, including the complete opening collection. The independent Collider calculation checks the authored streams of all 162 runs. The pilots are local calibration records. The additional comparison of whole charts tests the law and is unavailable to either detector.
