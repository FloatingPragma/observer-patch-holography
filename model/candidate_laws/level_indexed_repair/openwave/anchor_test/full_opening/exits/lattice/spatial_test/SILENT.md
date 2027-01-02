# Predicting 11 without any of its neighbours' books

**2a and 2b · OW-03 and OW-30.** The first 18 signed entries at each of 28 observers predict the two payment patterns and all seven gaps on [observer 11's pilot clock](PILOT.md). Leave out 11 and its three neighbours, including 0, which sends the pilot. Leave out 32 through 37 as well. The panel reads no payment to or from 11, no relayed credit, no preparation label and no clock shared between observers.

The [original calculation](pilot.py) used receipts from 11 at its neighbours. They helped identify the funding point at 0 and the groups of responses at 14 and 18. That calculation used neither the contents of those packets nor a match to the sender's issue number at 11. Here we remove even the receipt signs by excluding all three neighbours.

## How the 28 can make a forecast

Keep the [same preparation rule](PILOT_PLAN.md) at Level 0 opening 1744. Begin after clearance, with one retained unit each. Give 300 to 1. Give 300 to 0 upon reaching two new receipts, then two to 32 upon reaching 54, finishing each intake. Each observer in the panel shares just the local order and door or payer of the first 18 postings after launch. We chose this test after seeing the records.

1. Take the first outgoing door on each shared book. An incoming payment cannot turn it. For each of the ten missing books allow all three first doors. This includes possibilities whose preparation has not been shown.
2. Apply the [ordinary service](../../../../../../service.c) and funding rule to each possibility. A choice can wait until that worker first pays. Discard a possibility only if it disagrees with a shared entry. Even the grant dates at 0 and 32 are computed separately in each case.
3. For each survivor, count payments from 0 to 11. For receipts 127 through 133 predict whether 14 and 18 pay in that intake. Each gap to the next pilot contains one issue plus those two bits because 11 spends the whole intake.

The actual first doors are among the choices. Agreement of all survivors therefore suffices for the forecast. After fixing the answer, the [checker](silent.py) verifies that all 28 prefixes precede pilot 127 by paths of recorded payments and local order. The observers compare books afterwards. Sending a forecast message was outside the experiment.

| Starts | One choice left | Two left | Three left | Correct on all three sequences |
|---|---:|---:|---:|---:|
| Earlier signed replay, ordinary priority | 520 | 2 | 258 | 780/780 |
| Added [native records](pilot.json.gz), each priority | 60 | 0 | 16 | 76/76 |

Three choices differ only in the first door at 0. On (1, 18) and (15, 18) the two choices differ at 11 itself and at 14. Even then all survivors agree on the measured answers.

## When information is missing

With only five entries apiece the entire panel agrees on blank and a grant at 34. Their seven gaps are **3 2 2 2 2 2 2** and **2 2 2 2 2 2 3**. On the sixth entry only observer 23 distinguishes them. It pays 12 on blank and receives from 34 on the other trial. This sets a lower bound for the panel. We have not established the minimum length that suffices.

On blank and (2, 10), an extra grant to 18 upon reaching 212 receipts leaves all 28 prefixes unchanged. Both priorities now miss all three sequences. The forecast requires the stated funding schedule. It establishes a prediction of local counts under that service. A physical duration and a frequency of free matter remain open.

Run `python3 -IBS silent.py` here.
