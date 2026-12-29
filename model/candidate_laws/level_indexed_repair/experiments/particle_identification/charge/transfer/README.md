# A signed reading transferred two contacts by one collective release

With a different guide, [two grants at one station suffice](PAIR.md). An outside receiver distinguishes a signed launch from its neutral control after one further grant, even when every earlier outside record agrees.

**On its second receipt, the target holds the entire signed change from the cold opening and the only unit available for an immediate task.** This happened for both signs on separate three-station Level 202 preparations. A grant at the signed source and four simultaneous grants at the neutral relay suffice. The next ordinary payment uses the available unit and leaves the signed reading at the target. [Preparation and controls](PLAN.md) · [Paid records](books.json.gz)

## What the observers measured

Call the source S, the relay U and the target T. Their calibrated stock weights are $q,0,-q$ in arithmetic modulo three. At a site with holding $n$ and ready door $h$, the local inventory is $nq_u+b_u(h)$. We compare each station against its own cold opening. Only S and U initially hold one unit each. A payment to $v$ transfers $q_v$ from the payer’s inventory to the recipient’s, including the payer's change of door. The calibration covers every site carrying a nonzero weight or door offset. [Calibration and conservation proof](../CLASSIFICATION.md)

U pays S twice, T twice and its third neighbour once. S pays all three neighbours, with its return to U on S's second credit. U issues the second payment to T on **U's first receipt credit**. Originally only S had a signed increment. Its two incoming payments bring its increment to $3q=0$. The two payments to T bring T's increment to $-2q=q$. All other stations have zero change at that comparison. Earlier the signs can be divided among the three sites.

On disposable copies of each paid cut, S, U and T try each of their own three tasks. Counting the grants needed for a positive price, including earlier free attempts at the same door, recovers the holding and ready door. These three local inventories agree with the independent ledger of paired scientific payments. T can spend one unit without assistance on its second receipt credit. Its ordinary issue then reaches 32670721 on the positive preparation or 32676887 on the negative preparation. At that later cut no further issue is payable and T retains the signed increment. [Price calibration](../circulation/repetition/README.md) · [Independent reader](check.py)

## What the controls distinguish

Values below are changes relative to each setting's cold opening, in the order S, U, T. All other station changes are zero at clearance.

| Grants and guide | Scientific payments | T’s incoming payments | Final local changes |
| --- | ---: | ---: | --- |
| Blank | 0 | 0 | (0,0,0) |
| One at S | 1 | 0 | (q,0,0) |
| Four at U | 6 | 1 | (-q,-q,-q) |
| One at S, four at U | 9 | 2 | (0,0,q) |
| Same five grants, next door at U | 7 | 2 | (-q,q,q) |

With the changed guide T has exactly the same complete scientific journal. Its first two entries are receipts from U, and its third entry is its own payment on credit two. S receives only once. In the standard preparation U pays T at local entries 2 and 6, on credits 0 and 1. With the changed guide it pays at entries 1 and 4, both on credit 0. Comparing U's issue credits distinguishes the two histories even though T's receipts and available work agree.

The extra charged source grant also has a different interpretation when the four relay grants are held fixed as a control. Subtracting that pump-only run from the combined run gives **$(q,q,-q)$** at clearance. Complete concentration at T describes the entire five-grant preparation against its cold opening.

The paid records establish a two-contact transfer between specified observers on supported guides. They also resolve exactly where its charge and available work part company. The two sign preparations use different addresses. Independent motion over further contacts, a response to an electric field, and the spin and mass of an electron require additional measurements.

Run `python3 -IBS check.py` in this directory to score the archive using the standard library. Run `python3 -IB acquire.py` with NumPy and a C compiler for native replay. All 20 exposures include bilateral scientific records and separate task challenges, with both receiving priorities. Collars of four and seven give identical records. [Native acquisition](acquire.py)
