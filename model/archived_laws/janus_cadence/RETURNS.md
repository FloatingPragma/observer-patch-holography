# Can a sender separate a contact response from waiting?

[Janus Cadence](README.md) is a test of a proposed change to Janus, the reference law. The final law is open. The measured intervals are local entry counts. Each comparison here uses actual words from full settlements. A calibration and a later release with the same opening products are separate runs with fresh draws.

## 2b · Equal returns from different openings

[First plan](PLAN.md) · [Reader](trial.py) · [Records](results.json) · [Calculation](TIMING.md#why-every-passive-self-return-ties)

Take 80 launches each under openings A and B. Each launch has one negative product. Read the ten later products of the sender. All 800 comparisons tie. Interchanging sender and receiver preserves every off-site reading within either opening. Comparing the two openings changes 10,780 off-site products. The theorem concerns the passive product, with opening words, receipts and other comparisons withheld. A home that sees its opening can have more information.

For example, the passive returns at 20 both read 11000110001, including the launch. At 23 the two responses to that same sender read 00101101110 and 01010100101. A detector at 23 reverses the first pole on its next word after the first negative product after launch. The first difference from the passive return at 20 occurs at five in A and three in B. Waiting one more entry gives six and four. The reverse experiment gives the same counts. With an empty launch the detector never acts and every measured product stays positive.

## 2b · Withhold the wait

[Equal-arrival plan](DELAY_PLAN.md) · [Reader](delay.py) · [Records](delay.json)

Let $p$ be the first response count and $b$ the wait. The extra response starts at $2p+b$. Given a first change at five the sender could have $p=2,b=1$ or $p=1,b=3$. In the [response series](TIMING.md#a-return-that-separates-the-two) the unknown wait translates the extra response without changing its shape. Divide the passive cross response by $1+z$ to get the coefficients of $G_{20,23}$. In bits this is the running sum modulo two. From the first one the first six coefficients are 110110 in A and 110011 in B. This calculation fixes the two templates. A detector able to send a sequence of its own could change that shape.

Use a separate passive calibration for each direction. Subtract it in bits. With the direction, wait and opening hidden from the shape reader, give it up to four positions starting at the first difference. For first differences at five, six and seven it recovered all twelve combinations of contact and wait in the two directions and predicted all twelve later withheld bits. For the four first differences at eight it saw only 110. Both explanations survived. The [test](test_records.py) also checks every visible wait in these books against the templates. No observation beyond settlement is claimed.

## 2a · What one home learns on a free start

[Ordinary start plan](PILOT_PLAN.md) · [Local reader](pilot.py) · [Records](pilot.json)

Each home sees its own product $x_t$ and the three preceding neighbour products that reach it at the next entry. Let $d_t$ be the three differences at position $t$ and $a_t=d_{t-1}+d_{t-3}+\cdots$ through nonnegative indices. A triple $m$ of contact choices must satisfy

$$
x_{t+1}+x_{t-1}=\sum_i \left[d_{t,i}+m_i(d_{t,i}+a_{t,i})\right].
$$

Use the launch again for $x_{-1}$. Enumerate the eight choices and keep every solution for $t=0$ through 5. The reader receives stable stream order, with no opening, chart, address, copy or forecast target. At each of the four following decisions let it see the next direct receipts and earlier local products. Keep the original solution set. Report a bit only if all choices predict it.

On sixteen free 80-home starts, 1,150 local prefixes gave one solution, 129 gave two and one gave four. The reader determined 3,615 of the 3,840 directed contact choices. Both ends separately determined the same choice on 1,727 of 1,920 contacts. Among 15,360 individual actions in the forecast windows, 14,911 were determined. Their sum gave 4,869 correct next products with 251 abstentions and zero wrong predictions. Immediate action everywhere missed 2,220 of the 5,120 products. These are counts on overlapping records.

Use the same opening products for passive and active releases in each direction across one reserved contact per start. Of 32 returns, the first change alone admits two explanations in 27. Combining the sender's earlier choices with that change identifies 31 waits and leaves one tie. At the responder the direct launch report arrives at position one in all 32 cases. The peer's own product changes on that entry in 14 cases and one entry later in 18. The additional count can be attributed to local processing on this construction.

## 2a and 2b · Three controlled comparisons

[Calibration plan](CALIBRATION_PLAN.md) · [Reader](calibration.py) · [Records](calibration.json)

Fix the opening products and vary the launch. For each home the three differences $d_0$ are known from the local launch and the received neighbour launches. There is no stored action yet. The next local product gives one bit about three unknown contact choices. Flipping any subset of the neighbouring openings realizes every local choice at a given home. With launches chosen independently of those choices, two binary answers cannot distinguish eight possibilities, even if the second question depends on the first answer. This bound concerns only the specified product reader.

**Use three launches across the entire screen.** The instrument assigns a three-bit label to every home. In each group of a home and its three neighbours the labels must be distinct and their sum modulo two must be nonzero. After subtracting the central label, the three differences are nonzero and distinct. Their sum is nonzero too. Hence the three differences are linearly independent. Launch each bit of the labels in turn. The three local equations determine the three choices. The [test](test_calibration.py) checks all eight choices at every home and checks that two of the launches always leave ambiguity. The greedy assignment succeeded on both supplied charts. Other charts might need another construction.

Each home has just the three local comparisons, with correspondence of incoming streams across preparations. The chart used to set up the releases stays with the apparatus. Both ends identified every contact separately. For a second test pool their answers with the matching of home names and the initial products of the corresponding free launches. Apply the response rule to predict the remaining products of those free starts. The chart of neighbours and launch alignment enter this pooled prediction. The free records also served in earlier checks. The calibration plan fixed the new return experiments separately.

| Homes | Directed costs correct | Later products correct | Errors with no storage | Fresh waits recovered | Beyond the book |
| --- | ---: | ---: | ---: | ---: | ---: |
| 20 | 960 / 960 | 1,280 / 1,280 | 612 | 8 | 8 |
| 80 | 3,840 / 3,840 | 12,800 / 12,800 | 6,384 | 16 | 0 |

The extra calibration also resolves the earlier tie retrospectively. All 32 previous waits agree. The shorter book ends at four. On a stored contact a wait of one would put the first change at five. The eight silent traces establish no value of the wait.

These are finite algebraic predictions and exact counts. They use no common noise between trials. They measure a conditional contact cost and an apparatus wait. Turning a product delay into distance would need an independent ranging operation and evidence that the extra count measures propagation. Here an ordinary receipt already carries the launch at the same entry in both cases.
