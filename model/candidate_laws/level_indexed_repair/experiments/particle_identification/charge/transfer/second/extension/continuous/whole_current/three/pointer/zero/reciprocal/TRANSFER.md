# Restore the original work readings with one reference source

Eight observers can recover their original work calibration after an unknown passive change attached at one of their stations. They need an original reference exposure, a changed reference exposure, the original shared contact roster and the number of repetitions in each trial. The source and the attachment can both be hidden during the science reading. The observers need the eight local port counts, which they can compare after the trial.

We tested three separately mounted extensions on the Level 202 laboratory. A reference exposure consists of repeated single grants from W until its working doors close a cycle. For each extension, six held interior sources gave 48 altered readings. The same decoder recovered all **144 of 144** original readings exactly, including all 48 on the extension through W that spoils the six-grant standard. The decoder uses each observer's actual issue count on one port per repetition. The separate audit opens the preparation labels and verifies every bilateral transfer. [Plan](TRANSFER_PLAN.md) · [Native books](transfer.json.gz) · [Independent reader](transfer.py)

| Blind reference result | Physical mounting used for verification | Held comparisons |
|---|---|---:|
| Change at R | 33360993 admitted beyond 33360904 | 48/48 |
| Change at K | 32674404 admitted beyond 32674429 | 48/48 |
| Change at W | 32674377 admitted beyond 32674416 | 48/48 |
| Changes at both R and W | Both neighbours admitted | Single-attachment calibration rejects the reference |

## What identifies the correction

Let H be the original eight-observer balance operator. Its application to a vector is local. Each observer triples its own reading and subtracts the readings of its working neighbours. Let r and r′ be the two measured W references on the shared sites, before and after the change. Compute δ = r′ − r. The one nonzero entry of Hδ names the contact a with the altered apparatus. If δ vanishes, the original calibration suffices on this domain.

Given the changed reading t′ of any interior science source, each shared observer i recovers its original reading by subtracting

$$\delta_i\,t'_a/r'_a.$$

Here t′ and r′ are measured on the **same** changed apparatus. Source identity, electric weights and the size or shape of the added region enter neither the calculation nor the fit. All six science sources across each mount used the same reference. Their different readings correspond to actual funded B, U, D, UD, UUD and UDD preparations.

To see why, eliminate the added passive workers from the finite ticket-balance equations. When they meet the original region only at a, the new operator on the original workers is H minus a scalar times the matrix that reads and returns only coordinate a. The scalar represents the return at that contact. Thus Hδ is supported solely at a and equals that scalar times r′ at a. The same equation for a science source has the same scalar times t′ at a. Since the original grounded balance is invertible, dividing the two expressions gives the correction above. The W reference reaches every shared site in this connected grounded region, so its per-cycle reading at a is positive. The proof allows any interior source on a restored cycle and any finite passive extension with a unique grounded response via that single station. [Paid balance and reciprocity](README.md) · [Earlier known-catcher prediction](../../../../../../../../../../photon/static_response/README.md)

## When two boundary contacts communicate

A second reference exposure at R lets the observers distinguish two independent collecting branches from an exterior route linking R to W. In the linked fixture the route passes through 33360993, 33360944 and 32674377. Only the eight inner counts enter the fit. The return measured at each contact from its own drive is 1/3 for independent branches and 8/21 for the joined route. The return between the two contacts is respectively zero and 1/21.

The W exposure locates the two contacts by their residuals. Compare the changes from W and R exposures, then read the two affected stations under each exposure. These two measured response vectors span both contact readings. For a science source, express its readings at those stations in this reference basis. Subtract the same linear combination of changes at every shared station. This works because every source confined to the aperture sees the same linear exterior response. Repeating W twice fails the reference independence test.

Both calibrations restored all 24 held readings from the independently acquired B, U and D exposures. With independent branches, a decoder treating their returns separately also recovered all 24 using the W reference alone. On the linked route that decoder still reproduced its W reference, then missed **all 24** science readings. [Two-contact receipts](multi.json.gz) · [Two-standard decoder](multi.py)

## Where source location becomes ambiguous

One grant at W and three grants **outside** at its new neighbour 32674377 give exactly the same per-repetition work readings on all eight shared stations. The added observer distinguishes them by one full extra turn through each port. This is a native positive control for the aperture limit. The test with two distinct live attachments also detects its own failed hypothesis from the reference exposure alone. The two-reference experiment below measures the extra return.

This calibrates the mean work paid through specified ports on completed cycles. The receiver still needs the repetition count. A different detector or an unsegmented one-shot trajectory needs a separate relation to this unit. With the law's native dependencies, `python -IB transfer.py --acquire` reproduces the archive. `python3 -IBS transfer.py` checks it using the standard library.
