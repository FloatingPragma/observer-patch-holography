# Can a message from the collision arrive before its travelling crest?

**Yes. Observer 63159 read a choice made at 65180 on its own 35th entry. Its first mechanical evidence distinguishing the joint launch from either single launch or the blank came on entry 43.** The source made this choice after the two launch payments met and after it had paid its next three jobs. The original travelling disturbance, its funding and all four detectors' work records were preserved. This pulse therefore travels more slowly than independently readable information on part of this preparation. [Bilateral records](books.json.gz) · [Original pulse](../README.md)

### Comparing two arrivals on the receiver’s own book (2a, 2b)

Mark the two actual launch paths separately. The two final payments arrive at 65180 from 65157 and 65171. When the second arrives, the source authors its unique pair page. In two otherwise identical trials let the source choose between two fresh payload symbols, 8 and 16. It first writes the choice either immediately after that receipt, or after its next three outgoing payments. The symbol is supplied at the source. Every subsequent transmission is an ordinary payment; no reader, relay or clock receives an additional grant. The issued and received bytes match on every link of each reported delivery path.

| Observer | First symbol, written at the joint receipt | First symbol, written three source payments later | First local work word distinguishing the joint launch | Paid issue closing the three-payer crest intake |
| --- | ---: | ---: | ---: | ---: |
| 64157 | 9 | 17 | 9 | 10 |
| 62751 | 17 | 27 | 19 | 22 |
| 62737 | 23 | **29** | **31** | 34 |
| 63159 (held) | 29 | **35** | **43** | 46 |

These are one-based entries, including issues and receipts, on unshifted launches. At 63159 the later symbol arrived on its 18th incoming receipt, by its sixth payment from clock 63156. The mechanical distinction came on its 22nd receipt, by its seventh clock payment. We compare the first differing *local word* against each control separately, before requiring the paid issue that closes the intake. The three distinct payers can already be counted one entry before that closing issue.

Waiting for one receipt from 65183 before launching adds six local entries to every message and mechanical date in the table. On the original 44-contact stripes the delayed fourth receiver never has a three-payer crest intake in this recorded window, though its first changed word is entry 49. Extending the stripes to 68 contacts yields all three payers and the closing issue at 52. Both earlier frontier comparisons survive. The raw work words agree with the corresponding independent hearings at physical window radii 47, 51 and 75. The two arm preparations begin at different stations before their collision. The source-written symbols start only after the collision; the later choice gives the mechanical signal a further three actual source payments of head start. [Fourth-receiver controls](../loop_response/RELEASE_PLAN.md)

### Why this is the earliest possible message on these payments

Fix the physical payment opportunities and their recipients. Compare two choices initially known only at the source. A receiver can learn the choice only from its own earlier information or a payment from someone already informed. The native union of payload bits attains this bound: every informed payer copies the symbol to every payee, which retains it. Induction over the receipts proves that any protocol restricted to this same traffic and using no side channel reaches a subset of these informed observers at each cut. Native half-services freeze the outgoing words on one lane before the other lane receives them. Processing the receivers’ inlet priorities in order therefore gives the same bound at an individual receipt. The reader checks the first differing symbol on each complete local prefix and a time-ordered chain of matched bilateral payments back to the source. [Finite implication](PaidFront.lean) · [Independent reader](read.py)

The immediate symbols used 5, 9, 13 and 17 transfers on their witnessed paths. The shortest physical contact counts are 5, 7, 11 and 15. The first deliveries took 5, 11, 15 and 19 ordinary half-services after the choice. Only the nearest receiver attains the one-contact-per-half lower bound here. These layer counts bound microscopic dependence. Inferring an invariant speed requires independent physical ranges, elapsed times and moving observers on the same channel. Neither an optimal information relay on fixed payments nor the slower work crest identifies a photon.

The held comparison also transfers to complete Level 202 openings. At 63159, fifteen contacts from the source, the later message has arrived by ordinary layer 23 and all four mechanical controls have reached their first differing word by layer 29 (27 and 33 on delayed launch). A register after $h$ halves depends only on its initial $h$-neighbourhood. The four mounted source payments used two contacts about 65180 after at most four prior ordinary halves. Thus matching the marked opening, source operations and working contacts through radius **44** suffices for the immediate-launch comparison, **48** for the delayed one. The 68-contact preparation covers both. The argument transfers the two first readings to arbitrary legal exteriors; the delayed 44-stripe fourth clock’s later missing crest is a separate finite-window result. [Physical atlas and locality proof](../support/README.md)

### The signed source page has its own control

With the immediate extra symbol, all four observers also receive the **original** naming 65180 and its second source credit (fifth after delay), at the same entries as the symbol. Without that extra symbol each site first acquiring exactly the two marks authors its own pair page before accepting copies. All four then name themselves. If the source waits three payments before choosing the fresh symbol, all four likewise keep local originals, even though they do receive the later source choice. A two-mark payload alone therefore cannot authenticate where its marks met.

Run `python3 -IBS read.py` for the finite checks or `python3 -IB acquire.py` for the native 66 preparations.
