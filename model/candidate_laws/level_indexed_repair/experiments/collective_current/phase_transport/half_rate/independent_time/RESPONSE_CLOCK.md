# Can neighbouring observers time a response at U?

**2a and 2b · Level-indexed repair v0.1 · Retrospective.** Six extra observers settle the [midpoint question](DOORS.md) under its timing assumptions. A second comparison drops simultaneous arrivals and times a different event, the first payment in each response. Two Level 202 observers then share a regular interval if certain delays repeat. Allowing one more bit of local information to affect a delay changes that conclusion. The final law remains open.

[Settled books](passive.json.gz) · [Preparation and signal](PASSIVE.md) · [Exact reader](response_clock.py)

## 2a · What the observers record

Use openings 1, 12, 54, 71 and 84 of the passive release on the two bounded Level 202 patches and the complete Level 5 sphere. Keep each opening and placement separate. Add six books to the [fifteen](flight/jobs.py).

| Role | Level 202 | Level 5 |
|---|---|---|
| U, D, C | 65180, 65178, 65183 | 2034, 2032, 2039 |
| P and S | 65157 and 65171 | 2045 and 1941 |
| Additional observers | 65165, 65166, 64130, 65176, 65155, 65158 | 1995, 1998, 2020, 2036, 2043, 2046 |

An intake is a maximal run of receipts. Its response is the next run of payments. Count the first 80 intakes at each station. Match a payment to its receipt by the two stations, ordinal along the directed contact and payload. Use matches with both response indices in the window. Keep outside payers in the intake. Reversing priority reverses each intake and leaves the matches unchanged. Count each pair once.

## 2b · Do the two halves agree?

Use the original assumption of coincident arrivals within each intake. Each directed flight takes a fixed positive time. Handling takes a positive time specific to the station and the unordered set of payers. Compare the first two gaps at U along the returns through S and P.

With 15 observers the [unequal fits](DOORS.md) work. The [two-route comparison](paired_arrival/README.md) fixes the midpoint with 31 observers. With 21 observers **the gaps must agree**. All seven handling times at C, one for each nonempty payer set, agree by intake 80. The table gives the first common cutoff on the 21 books that forces the two gaps equal. The calculation uses later records to constrain earlier intervals.

| Opening | First patch | Second patch | Level 5 |
|---|---:|---:|---:|
| 1, 12 | 61 | 63 | 36 |
| 54, 71, 84 | 45 | 45 | 36 |

The reader tests the difference of the two return durations directly at that cutoff and one intake earlier. Each later cutoff retains the earlier equations. A common flight and handling time of 32 each fits the full window with strict local order. A nonzero remainder before the cutoff therefore allows a small perturbation preserving positivity and order. The record does not establish coincidence.

## 2b · Timing the first payment instead

Let $B(u,i)$ date the first payment in response $i$ at $u$ in an effective description. For a payment from this group received in intake $j$ at $v$, suppose

$$
B(v,j)-B(u,i)=L(u,v,I_{v,j})>0,
$$

where $I_{v,j}$ is the full set of payers at the receiver. This is a repeatability assumption on an entire passage, including the other work before the payment leaves. It ignores the sender's previous intake, the payment's position in the response and older history. Require strictly increasing local dates. Neither receipts nor payments in a group need share a date.

**Omit every equation entering U.** Keep U's outgoing matches and response boundaries. Let $T=B(U,2)-B(U,1)$. The table counts consecutive gaps from the first that must equal $T$. Each fit has its own unit.

| Observer | First patch | Second patch | Level 5 |
|---|---:|---:|---:|
| U | 57 | 59 | 1 |
| D | 56 | 58 | 1 |

On Level 5 the first comparison at U is the definition of $T$. The next gap is free. On the patches the common rhythm outlasts the four-mark work signal. The times come from fitting the matched passages, with no scheduler dates.

## 2a · Which response follows a payment?

Hide the incoming matches at U from the calculation. Supply one anchor per contact. P's response 1 pays into U's intake 1 and S's response 2 pays into intake 2. Assume the total passage duration on each of these two contacts repeats at its own anchor value regardless of companions at U. For a payment in response $i$ of sender $s$, with anchor $a$, place it at U's intake $j$ only if the exterior equations force

$$
B(U,j)-B(U,a)=B(s,i)-B(s,a).
$$

Strict local order allows at most one answer. A single compatible assignment finds a possible index. Integer elimination checks the equality in every assignment. Then compare with the sealed matches. This is a reconstruction from the remaining books, including later payments. U's group boundaries are available throughout.

| Per opening, anchors excluded | Sends through response 80 | Placed correctly | Unresolved | Placed by counting links |
|---|---:|---:|---:|---:|
| First patch | 79 | 59 | 20 | 71 |
| Second patch | 79 | 61 | 18 | 73 |
| Level 5 | 69 | 21 | 48 | 47 |

All **705** placements agree. The **430** unresolved sends include three per opening on each patch whose receipts fall beyond the window. On the first patch S's responses 67 and 69 reach U at 71 and 73. On the second, 70 and 72 reach 73 and 75. These account for all 20 placements where copying the sender's index fails.

**A simpler fit.** Give every passage the same duration, including those entering U. Within each connected component count one step forward per passage and one backward against it. The resulting ranks place 955 sends correctly, including all 705 above. The extra predictions require stronger assumptions. Agreement with the books cannot select a physical rate.

**Order alone.** Find the last U response preceding the sender's group through local order and the visible matches. Guess the next intake, advancing past any previous guess for the same sender. This rule agrees on all 705 placements, including the 20 offsets. Among the 430 remaining sends it gets 350 right and is one intake early on 50. The other 30 land outside the window. The order rule is a guess. Precedence alone supplies a lower bound.

There is a difference on the sphere. Add the enrolled neighbours within two steps of the original fifteen, giving 41 observers. In each opening S's response 28 still gives the order guess 27. The exterior equations now force $B(U,28)-B(U,2)=B(S,28)-B(S,2)$. The S anchor puts the payment at U's intake 28, as recorded. This case was selected after inspecting the errors.

**Why even this success cannot validate the delay model.** Under [alternating service](../../../../../SPEC.md#opening-and-service), a payment is delivered in its issue half-service. When the receiver retains its reserve and answers in the next half-service, assigning one step to each passage fits automatically. More directly, the reader verifies a common positive length on every full panel, including the masked matches. Every equality forced on the exterior must hold in this particular assignment. With the two anchors it therefore recovers the recorded intake whenever the answer lies in the window. The counts measure how often removing equations leaves a unique answer. A test of delay stability needs a preparation where the response can be held back. Service order provides no physical unit.

## 2b · Can an uneven clock still predict a joint response?

Repeat the [two routes to S](paired_arrival/README.md) with all the early matches on the 21 stations. This test uses the first 80 intakes for calibration, including those at U, and no anchor. From D's responses 82, 85 and 88 follow D → A → B → S and D → C → U → S, with A = 65173 and B = 65174. Use the intermediate books through the two final issues. Leave the later matches at S out of the calculation.

For the final step let either contact take **any** of its three calibrated payer sets at S. Even allowing the two sets to differ, the two sums of passage times agree for all nine choices. Both paths start at the same response. Since S's response dates increase strictly, the two payments must belong to one intake. The inference needs each last set to have occurred in calibration. A new set would leave its duration free.

All **30** pairs share an intake. In each case the two payers are B and U, a calibrated set. S records the three pairs at 95, 99 and 103 on the first patch and 99, 104 and 109 on the second. The calculation predicts common membership only. The next payment on the U link misses each pair. The openings repeat histories.

**Why the result survives an uneven clock.** Allow an additional signed delay $g_u(I_{u,i})$ on the right of the passage equation, common to all payments leaving a given response. Take $g_S=0$. Define $R(u,i)=B(u,i)+g_u(I_{u,i})$. Then

$$
R(v,j)-R(u,i)=L(u,v,I_{v,j})+g_v(I_{v,j}).
$$

The right side still depends only on the directed contact and the receiver's payer set. The integer proof of equal sums uses only these linear equations. Both paths start at the same $R$ and end at S, where $R=B$. Thus the pairing survives even if U's own response intervals vary. A sender delay specific to the outgoing contact need not cancel this way.

## What breaks the clock?

One assignment gives each passage 64 units and leaves at least 32 between consecutive local responses. Delay the start of each response at U by four units exactly when P paid into its intake. All matched durations stay between 60 and 68. P and S still have constant durations into U, now 68 and 64. The first two gaps at U become **124 and 132**. At the receiver the change already depends only on the payer set. For payments leaving U the delay needs just one extra bit about U's own intake.

Both assignments allow each later payment in a response to follow the first by one or two units. Place the at most three receipts in order in the three units immediately before the receiver's response. Every matched payment precedes its receipt. These are witnesses on the stated window. An independent comparison sensitive to sender delays is still needed for a physical clock. The absolute scale, proper time and rest energy remain open.

Run `python -IBS response_clock.py` here. The [archive loader](passive.py) checks the SHA-256 of the decompressed records. All tests are exact on these selected releases. They provide no sampling estimate for other openings.
