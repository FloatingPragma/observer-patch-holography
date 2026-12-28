# Which link prices can observers recover from a circuit?

A grant travels from observer 32 to 5 in three paid contacts. The shortest route starts through 25. Observer 32 also has a second working neighbour, 21. Every simple circuit through 32 uses both links once. Raising the price of the link to 25 by a quarter and lowering the price of the link to 21 by a quarter leaves **every simple circuit** at its old price. The cheapest route from 32 to 5 rises from 3 to 3¼. This is a prediction for two candidate energy assignments using the [measured contact graph](../README.md). [Registered experiment](PLAN.md) · [Readings](readings.json)

## What the observers recorded

On the complete Level 0 opening, observers steered one funded grant around each of 36 eight-contact circuits and 12 ten-contact circuits. They also ran a one-link route to each neighbour of the six stations with two working contacts. Each program ran in both directions on both intake priorities. Each had a control that parked the same grant at the terminal, ready to withdraw through the same door. In the circuit exposures the terminal recorded the return on its first new receiving credit. Every active relay's received and issued tickets, in order, match across the two ends of the contact. [480 trials in the local books](books.json.gz) · [Independent decoder](read.py)

The 240 routed exposures incurred **1,680 travel payments**. All 240 routed and 240 parked preparations released one withdrawal through the matched door, after which the terminal refused a second payment. The return receipt and the affordable withdrawal therefore answer different questions. The observers can distinguish all the routes. This withdrawal instrument gives zero circuit-minus-parked excess at every route. [Acquisition](acquire.py) · [Replay the experiment](https://ldc.floatingpragma.ai/?view=openwave&experiment=junction-work)

## Why six additional comparisons suffice

Suppose an independently identified static flux preparation costs $w_e$ on occupied link $e$, the same in either orientation, with additive costs across links. Allow all 54 prices to differ. For any current with zero divergence modulo three, both links at a two-neighbour site have nonzero residue or both have zero residue. Their opposite price shifts cancel. The six sites 32–37 involve disjoint edge pairs and give six independent invisible changes. Even the entire collection of closed-current prices can have rank at most 48.

The measured graph attains that bound. Each registered circuit supplies a row of zeros and ones marking its used links. Elimination modulo 1009 certifies 48 independent rows over the rationals. At each two-neighbour site take the price difference of its two one-link preparations. Adding these six rows gives an invertible $54\times54$ matrix $A$. Thus six independent scalar comparisons are necessary after a complete loop calibration and these six suffice. [Circuit selection](design.py) · [Exact rational inversion](read.py)

For independent physical interpretation, subtract the closed preparation’s vacuum and apparatus baseline. In each open comparison also calibrate the source and sink energies at the chosen stations. Reversing a path checks directional effects while common endpoint self-energies survive reversal. If each corrected circuit price and each individual one-link price has error at most $\eta$, a signed difference has error at most $2\eta$. Multiplying those errors by $|A^{-1}|$ gives at most $37\eta/2$ on any recovered link price. The bound permits correlated errors.

The native receipts identify the matrix and test the withdrawal control. To use it for OW-22, supply the independent energy readings on the same flux preparations, test additivity on a held path and calibrate its physical range. The 32-to-5 comparison above distinguishes alternatives that agree on every closed current. [Signed work certificate and Cornell subtraction](../../STATIC_WORK.md)

From this directory run `python3 -IB read.py` to check the archive and inversion using the standard library. Run `python3 -IB acquire.py` with the candidate's native simulation dependencies to repeat all 480 exposures.
