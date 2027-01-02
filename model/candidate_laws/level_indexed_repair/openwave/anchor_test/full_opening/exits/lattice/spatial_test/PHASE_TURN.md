# One extra unit reveals which stream leads

**2a and 2b · OW-03 and OW-30.** Observer 11 sees two streams of four payments
every seven ticks. On two preparations it makes exactly the same sequence
of outgoing payments **by count**. Give it one extra unit. Later it can
pay all three neighbours together on **one tick in seven** in one case
and **three in seven** in the other. Each incoming stream still has the
same pattern up to rotation.

[Signed books](phase_turn.json.gz) · [Check or repeat](phase_turn.py) ·
[Pilot clock](PILOT.md)

## The local experiment

Use complete Level 0 opening 1744, placement one, stock four. Settle, then
clear one grant at each listed site separately in order. Start new counts.
Give 300 at 1, then 300 at 0 when its receipt count reaches two, then two
at 32 when its count reaches 54. Complete each intake before acting.

At 11 each payment from 0 is a pilot. Record whether 14 and 18 pay in
that intake. Count how many neighbours 11 pays before receiving again.
Read pilots 106–112. On fresh copies either do nothing or give 11 one
unit immediately after the intake containing pilot 113. Read again on
127–133, closing at 134.

| Preparation | Earlier 14 | Earlier 18 | Later counts without grant | Later counts with grant |
|---|---|---|---|---|
| (0,25) | 0101011 | 0110101 | 1322223 | 2222322 |
| (2,29) | 0110101 | 0101011 | 1322223 | 2231313 |
| (34,37,29) | 0110101 | 0101011 | 1322223 | 2231313 |
| (2,10,6) | 0101011 | 0110101 | 1322223 | 3132222 |

Calibrate on the first row. The grant rotates the streams left by two
and four places respectively. Apply those shifts to the earlier streams,
then add them and one pilot per tick. This predicts every later entry
on rows two and three. **Row four breaks the rule** despite exactly the
same earlier streams as row one. Both streams there turn by six. Earlier
counts and phases alone cannot specify the response.

## Move the switch to 17

Instead give 17 two units when it reaches 210 new receipts. On (2,10,3)
the earlier streams are 0101011 and 1010101. They exchange places on
(2,10,28). Both give 2222223 without the grant. The first case calibrates
left turns of two and six, giving 2313222. These shifts predict 3131322
on the second. Replacing 3 by 12 or 28 by 31 repeats each answer.
On (2,10,24) the forecast gives one triple and 11 records three.
Local order and matched payments put each grant after pilot 113 and
before pilot 127. The grant at 17 need not fall at the same pilot on
every preparation.

## What kind of phase?

Among the [earlier triples](pilot.json.gz) with both streams rotations
of 0101011, let the second lead the first by a left turn of zero through
six. The later triple counts are **4, 1, 3, 2, 2, 3, 1**. Opposite turns
give the same count. The intervention separates some of those pairs.
With uniform sampling of the seven ticks each payer's own rate stays
4/7. These probabilities describe a supplied sampling rule.

The curve rules out a **single cosine** with a constant phase step
and a fixed offset. Successive differences start at −3, 2, −1.
For a cosine they obey $d_{j+2}=2\cos(\theta)d_{j+1}-d_j$.
These three require $\cos(\theta)=-1$. The count would then repeat
after two steps, whereas the first and third counts are 4 and 3.

This measures relative timing on a driven train. A classical coincidence
counter gives the entire curve. On these windows 11 receives a pilot and
the two recorded bits, then spends exactly that many units. The signed
books already identify the payers. The detector does not establish
coherent alternatives, a quantum phase or a free frequency.

The examples and rotations were selected retrospectively. Run
`python3 -IBS phase_turn.py` to check the records or
`python3 -IB phase_turn.py --native` to repeat the nine preparations
with and without the extra funding, both priorities and both traversals.
