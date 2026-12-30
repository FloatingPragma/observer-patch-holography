# Two powered bonds predict one another’s response

Two pairs of observers counted payments on the same Level 202 pickup. P joins 32674307 to 32674310 and Q joins 32676868 to 32676893. A positive current is the number of payments in that direction minus those in reverse, over the cleared batch. Before the first service, two different homes each received 4,032 grants. The signs below identify which end of each bond received the funding. Either endpoint can verify its bond count on its own signed book. The before-and-after door surveys used spare copies.

| Funded ends (P, Q) | Net payments on P | Net payments on Q |
| --- | ---: | ---: |
| +, + | 2,142 | 2,070 |
| +, − | 1,722 | −342 |
| −, + | −182 | 1,650 |
| −, − | −602 | −762 |

Subtracting the last row from the first gives **(2,744, 2,832)**. Subtracting the third from the second gives **(1,904, −1,992)**. Both match the [public forecast](https://github.com/FloatingPragma/observer-patch-holography/commit/431569b422a0ba1598bff75b373def6c95374372). The two separately powered bonds had given the response columns (2,324, 420) and (420, 2,412). Their cross responses agree at 420. Every one of the 39 directed door counts in each joint trial equalled the sum from its two separate sources. The two service orders, two intake priorities and two collar widths gave the same currents. Widths three and five gave identical books within each setting.

### What the positive response measures

The symmetric two-bond matrix has first diagonal entry 2,324 and determinant 5,429,088. Its quadratic form is therefore positive on every nonzero real combination of these two calibrated directions. The two joint measurements test the sum and difference directions directly. There is also an independent way to read their positive values. Subtract the net payments of the opposing trials on **every** bond, square each difference and sum over all 12 internal and 15 exterior bonds. Divide by 4,032. This gives **5,576** for the sum drive and **3,896** for the difference drive, exactly the signed sums read at P and Q.

The equality follows from balance. Each worker regained its surveyed door and ended with one resident in each trial. Its difference in complete turns, called $t_u$, equals its difference in payments on each outgoing door. Assign zero turns to exterior receivers. The net difference on bond $uv$ is $t_u-t_v$. Summing squared differences over bonds gives the sum over workers of $t_u$ times their net funding difference. Funding differs only at the four driven ends, by 4,032 each with the indicated signs. This proves the equality from the same observed payments and balances.

Every trial spent the same 8,064 grants into the collecting outlets. The square sum distinguishes the two response patterns even at that equal expenditure. Interpreting it as *stored* energy needs a further work or recovery measurement. Coupling this response to the sign of independently identified electric charges also remains open.

Read [the archived signed books](books.json.gz) with `python3 -IBS read.py`. Reproduce the native runs with `python3 -IB acquire.py` in this directory.
