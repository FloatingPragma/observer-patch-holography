# Can an outside observer identify the nine messages?

**Yes.** Observer 527 can read the message using its own payer sequence, with no ticket numbers or absolute date. Observers 368 and 284 recover the same answer across a separate chain of payments. From the first reading 527 also predicts which payments will be absent at 539. All 205 absences and 7,880 presences on the 49 openings outside the calibration set agree.

This is level-indexed repair v0.1. The final law remains open. The signal identifies a preparation class on two funded paths. The two instruments share a drive. The measurements do not identify a freely moving particle, a charge under a gauge symmetry or elapsed proper time. · [Can each stream measure a common duration?](SCALE.md)

[Plan](OUTSIDE_PLAN.md) · [Native acquisition](outside_settle.py) · [Blind readers](outside.py) · [Finite proof](exterior_proof.py) · [Archive](outside.json.gz)

## 1 · What is supplied

Complete Level 3, placement one, seed 61081, 51,000 units. Use the [two message encodings](MEMORY_PLAN.md) and add a third with the other ten internal hands varied as specified in the plan. The desired message and the weights used to set it are inputs. From station 0 transfer 1,800 units to each of five relay stations before release. Both receiver priorities run to settlement. Two traversals of each of the 52 openings agree in settlement fingerprint. The archived exterior book prefixes and contacts have SHA-256 `80491136c1b4d2e838e977cfa4370c185c5c2bdef55de8b985e7fd0a532d07d3`.

The interior books used in the [original experiment](MEMORY.md) are excluded. On the 34 repeated preparations, funding the relay leaves the first 590 pairs of omission bits at 527 unchanged. The active paths receive the same incoming payments from the exterior on each opportunity. This also explains why the two receiver priorities give the same payer sets despite different local orders.

## 2a · Use three training messages

At each observer a call consists of an intake and the triple of issues immediately following it. Ignore leading issues. An omission bit equals one when a named payer is missing from that intake.

| Reader | Left bit | Right bit | How to pair the bits |
| --- | --- | --- | --- |
| 527 | 520 absent | 524 absent | Same intake |
| 368 and 284 | 273 absent at 368 | 275 absent at 284 | Follow a payment from 368 through 375, 370, 277, 282 and 287 to 284 |

For the relay choose the issue to the next station immediately following each receipt. Match by directed contact, ordinal and payload. The six contacts separate the paired intakes by three rounds of the two lanes. The reader needs only the matching tickets to select the bits. The local reader at 527 needs no such matches.

Use the first encoding of messages 0, 1, 2 at ordinary priority. At each instrument take one common left word of length 144 and three right words of length 321 starting at call 101. For a test give the decoder just those lengths of bits beginning at an undisclosed call. Let \(l\) denote the cyclic displacement of the left word. Let \(b\) select the right template and \(r\) be its displacement. Both instruments use

\[
                       q=b+3(r-l)\pmod9 .
\]

An arbitrary common shift cancels. Allow independent shifts instead, and the same right template permits all three answers \(b,b+3,b+6\). The alignment matters. It need not tell the reader the starting call.

## 2b · Compare the readings and predict a fourth book

At starts 102 through 207 inclusive the full words give unique shifts at both instruments. All 106 windows per opening return the intended message. The decoder takes no opening labels or local credit numbers. The 527 sequences in the original first encoding had been inspected before the plan. The new relay comparison, the third encoding and the target at 539 were reserved. The three training openings include overlapping samples.

| Openings | Number | Correct messages per instrument | Distinct absences at 539 | Distinct presences at 539 | Errors with one-call delay |
| --- | ---: | ---: | ---: | ---: | ---: |
| Calibration | 3 | 318 | 13 | 482 | 26 |
| Other first encoding | 15 | 1,590 | 65 | 2,410 | 130 |
| Second encoding | 16 | 1,696 | 70 | 2,570 | 142 |
| Varied hands | 18 | 1,908 | 70 | 2,900 | 140 |

For the withheld target, use the same three training openings to record 321 bits for the absence of 542 at 539. The outgoing triple at 522 pairs one receipt at 527 with one at 539. Scoring uses these pairs. The prediction uses only \(b,r\) read by 527 and the three templates. Predict the 60 positions after the right window ends, starting at displacement \(r\) in target template \(b\). All predictions agree. The table counts a repeated target once per opening, giving 165 distinct positions per opening. The last column moves the predicted template one position back. These observations are correlated. Nothing here requires that 527 can deliver a forecast to 539 before the target arrives.

A subsequent check compares all shifts. The left words have 144 distinct rotations and the three right words have 963 together, for either instrument. The shortest prefixes resolving the separate contributions to \(q\) across all rotations are 123 left and 307 right at 527, and 143 left and 320 right at the relay. The reader compares the prefix against every rotation and retains every possible contribution. At one bit shorter two contributions coincide on a prefix. Since the two arms can be prepared independently, a fixed word on the other arm cannot remove that ambiguity.

## 1 · Why the prediction holds for all 531,441 initial hand choices

This deduction follows the measurements. It extends their domain by a finite check on the [specified service](../../../../../../../SPEC.md). It requires exactly one resident at every device site initially, the same contacts, the stated full external supply during the observation and the funded relay. It holds for arbitrary initial hands on the twelve device sites. The 52 complete sphere runs above are the measurement evidence. The following counts are sizes of finite sets in a proof.

### Project the service onto the two paths

Use round numbers only in the proof. A round serves the even lane followed by the odd lane. At the start of a round each even site has between zero and three spendable units. Each odd site has none, having spent its entire previous intake. This holds initially and persists because every neighbour can send at most once per visit. If a site has \(s\) units above its resident and next door \(h\), it issues through \(h,\ldots,h+s-1\) modulo three and advances by \(s\). The next intake counts the neighbours that chose the site, plus one per exterior working contact. The collector sends nothing. All of these statements follow from the service independently of the payload and book priority. The supplied reserves cover the first 600 rounds including the relay delays.

Thus the relevant finite cases at each round boundary are tuples of all ready doors and the spendable counts at even sites. For each arm start with every door tuple and zero spendable counts. Apply the issue formula once at each lane and take the set of possible successor tuples. Check equality of sets to detect a closed permutation. The [finite check](exterior_proof.py) gives

| Arm | Successive set sizes, beginning at the opening | First invariant set after | Distinct tuples checked |
| --- | --- | ---: | ---: |
| Left | 243, 243, 168, 156, 144 | 4 rounds | 707 |
| Right | 2,187, 2,187, 1,704, 1,190, 1,057, 992, 973, 963, 963 | 8 rounds | 7,978 |

The two right sets of size 963 differ. One more application to the latter set returns it exactly. The arms interact with the exterior only through the specified full inputs during this comparison, so the two checks cover \(243\cdot2187\) starting choices.

### Label the permutation with the measured balances

At the round boundary let \(P\) be the [vector of fractional balances](MEMORY.md) with spendable units included. Use labels \(U=-144P_{567}\bmod144\) and \(V=-963P_{516}\bmod963\). Their coefficients are integers. The check verifies the advances \(U\mapsto U+1,\ V\mapsto V+3\) on every edge and finds one tuple per label on each closed set. This is also the balance equation because the missing exterior inputs at collection have the respective weights \(1/144,1/321\). Thus the left arm has one orbit of length 144. The right has three of length 321. The invariant is \(V-3U\bmod9\), relative to the zero opening. Changing the boundary to a matched cut changes the reference by a fixed offset, since the exterior payment counts at each depth shift by fixed amounts.

At the beginning of round 101 the zero opening has labels 113 and 571. Each initial advance at 516 subtracts 368 from \(V\) for the first two advances. This is one modulo three and one modulo nine. The three right templates begin at 571, 203 and 798. The finite check reads each possible cyclic sequence on the closed set and matches it against the training books. It accounts for the three extra rounds to the relay endpoint. No other starting label gives the same training sequence. More strongly, the distinct rotations at each instrument identify the label using that instrument alone.

At any tested start the labels are therefore \(113+l\) and \(571-368b+3r\) on their respective cycles. Taking the difference \(V-3U\) relative to the zero opening proves the decoding formula. The output to 539 is fixed by the same right label, which proves the target prediction. These conclusions apply once both arms have reached the closed sets and the windows and their delayed endpoints remain funded.

This proof concerns the payer and issue patterns. It leaves absolute accumulated counts, source marks and retained pages outside the classification. It explains how a single observer can read the message without a running count and why a repeated pattern in that observer's book cannot determine an unrestricted elapsed time.

Run `python -IB outside_settle.py` to reproduce the archive. Run `python -IBS outside.py` for the scores and `python -IBS exterior_proof.py` for the finite check.
