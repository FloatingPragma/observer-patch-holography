# How much memory does U need after the two caps?

**2a · A comparison on the [four openings](RUN.md).** On a copy of
the J command stop just after the complete second S intake, before
any immediate replies. At this point all seven spending limits and
first payees coincide across openings. With the same future command,
U will give four different pairs of answers. Where can observers
read the missing information?

## Matching the stops

Use the same panel, priorities and marks as in [the native runs](RUN.md).
J and K impose identical caps and differ in whether the immediate
replies are enabled. For each opening the fourteen local prefixes and
all their earlier stop positions agree between these two runs. K
takes no further action before the seven single-buyer tests. Thus
its separate bids measure the unpulsed report at this point.

* Across the four openings in each of six panels, **all seven bid
  records** on K are identical. They give report 01 in the
  [four-report table](ORDERS.md#what-is-retained). The seven outside
  neighbours' signed prefixes coincide as well. This comparison does
  not give the decoder a carrier layout, opening label or the books of
  arbitrarily distant observers.
* At the same cut U's complete unmarked word has three possible values.
  Openings 14 and 1 have exactly the same word. After J they give
  **10 and 00** respectively at P3,S3. U's own book already gives
  $1-x$ by the presence of C at P2. A single extra answer from W,
  whether D just paid W, gives $y$. This predicts both later answers
  $(1-y,1-x)$. Without that extra information even all seven bids
  together with U's book cannot fix the first answer.
* Without U's prefix, B's last intake count is $1-x$ and W's is $1+y$.
  The two local tests are enough. The signed payer tests in the
  experiment keep the same information on the four inputs. This
  comparison presumes the laboratory identifies the intake limits,
  including an empty intake at B.

[The reader](orders_read.py) checks the matching prefixes and bids,
the collision at U and the counts. It also reconstructs report 01
at all 192 completed intakes of J or K, including within a longer
program. U's P3,S3 answers above use the one-command arms with a
passive continuation. A different continuation is a different question.

## An exact bound for these two answers

Draw the four openings uniformly. Ask for **both** answers after J
with one message sent before the replies. The decoder gets the common
bids, outside prefixes and the public instructions. Allow classical
randomness shared independently of the opening. No preshared
entanglement, opening-dependent timing information, other words or
further interaction are available. The probability of getting the
whole pair right is at most

$$
 \frac{\min(d,4)}4
$$

for $d$ classical symbols or one $d$-dimensional quantum message. Given
the seed, label the four possible output effects $M_i$ by the opening
each would identify. For density operators $\rho_i$,
$\sum_i\operatorname{tr}(M_i\rho_i)\le\sum_i\operatorname{tr} M_i=d$.
A classical message is a diagonal case. Identify any $\min(d,4)$
openings with distinct symbols to attain the bound. If U also keeps
its earlier word, the corresponding optimum is $3/4$ at $d=1$ and one
at $d\ge2$, by the collision and W's receipt above. Randomizing the
preparation is part of the proposed score. The replay is exhaustive.

The four-message requirement concerns reconstruction from specified
records. A complete observer journal is another resource. In particular
this calculation cannot certify quantum coherence, a physical Hilbert
space dimension or erasure of past records. Allowing unrestricted
classical information as in [the photonic memory question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005650/)
would permit exact answers with one quantum level.
