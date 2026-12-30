# A neighbour can read an earlier optical record after capture · OW-03, OW-30

**L receives exactly one payment from X. Its four source marks are identical in three exposures. An earlier signed record carried by that payment tells L whether the source was A or one of the two alternatives ACD and BCD.** L cannot distinguish the latter two from this receipt and its retained originals. This measures which information passes on after the optically prepared work stops at X. [Complete receipts](books.json.gz) · [Independent reader](read.py)

### What the observers saw (2a, 2b)

Use the [two-analyzer flight](../README.md). Keep the first setting AB and the second CD. The source-side donors prepare A, ACD or BCD at 1940. The first analyzer signs a positive reading for A and a negative one for the other two. Each travels the original 5,167 or 5,169 payments from 1940 to the initially vacant X (32676889). All arrive with the four marks ABCD on X's first receipt. Separate copies buy the [calibrated restored job](../../README.md). The entire six-stage sequence of paid words, including every mark on every ticket, is identical across the three sources in each circulation sense.

The law sends more than the marks printed on a ticket. An observer who first holds exactly two marks records that pair under its own name and local receipt count. An incoming payment also supplies the payer’s existing originals for any pair slots still empty. The independent reader reconstructs every origin using the paid records at both ends of each contact and local ordering. [Reference-law receipt rule](../../../../../../../service.c)

| Source at 1940 | Earlier payment on which X's retained original was written | Original at X, at buyer W and at W’s payee |
|---|---|---|
| A | 32677799 pays 32677792 on its receipt 1 | AB, writer 32677792, receipt 1 |
| ACD | 1936 pays 1943 on its receipt 1 | CD, writer 1943, receipt 1 |
| BCD | 1936 pays 1943 on its receipt 1 | CD, writer 1943, receipt 1 |

The first place where the two marks meet need not be the author whose page reaches X. On the A source, 32677812 already holds B when it receives A from 32677859 at credit 2. Seven stations in the full history author an AB page. The later one retained at X was written at 32677792. On ACD and BCD, 1936 already holds C when it receives D from 2033 at credit 2. It pays 1943, whose newly written CD page is the one that reaches X. These are the only two CD authors on either preparation.

W (32674310) and its payee 32674305 can compare the record after the job. Another worker, 32676891, already holds the same original before the job starts. These two final reports alone leave its path to W ambiguous.

### Isolate the transfer from X

On a fresh copy, leave X's next neighbour L (32676876) vacant before commissioning the source. Its entire book stays empty through the optical catch. Every earlier paid word, including all four physical selectors, matches the original mounting. Now grant one unit at X. Ordinary repair makes exactly one payment, X to L, then clears. X records its first debit, byte `78` in hexadecimal. L records its first credit, byte `7d`. Both bytes are identical across sources. L's previously empty pair slots now contain precisely the original shown in the table. The two paid contacts involved in authoring and eventual delivery can be matched to their respective payers. No common clock is needed.

Withhold the grant and L stays empty. Instead place the one grant directly at L. X and L now finish with one unit apiece, as after the actual transfer, but L has no receipt and no original in all three trials. The single paid X→L step identifies who delivered L's page. The triggering grant and X's resident are exchangeable as units of work. Both circulation senses and both Level 202 collar widths (three and four) give the same comparisons. The original signed and work calibration applies on the earlier mounting; changing L's opening here tests the transfer separately.

### Which preparations could a phase test distinguish?

Across all 80 work purchases in the parent archive, ten different masks arrive at X. Two purchases have identical **complete paid word sequences** exactly when their arrival masks agree. Observing those words on any mixture of these trials therefore distinguishes precisely the distributions of ten masks. The pair originals can retain additional information. On the three fixed-selector preparations here, the probability that L reads AB equals the probability that the source was A. Replacing ACD by BCD at any frequency changes none of L's received words or originals. This holds without sorting trials by a successful detection.

The extra reading comes from a classical record with an identifiable writer. The comparison establishes neither opposite coherent phases at rest nor a free matter-wave frequency. A phase-sensitive test needs independently varied relative phase on preparations with matched accessible classical records and matched work, followed by a held readout on the same excitation. [Rest phase and dispersion theorem](../../../../../../../openwave/PHASE.md)

Run `python3 -IBS read.py` here to verify the archive and `python3 -IB acquire.py` in the law's scientific environment to reproduce both collars. [Native acquisition](acquire.py) · [Replay](replay.json)
