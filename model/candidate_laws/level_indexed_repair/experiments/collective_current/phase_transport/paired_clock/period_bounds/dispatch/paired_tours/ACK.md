# How closely can P date a reply at N?

**2a and 2b · Bounded Level 202, two mountings.** P can sometimes determine
the **exact receipt number** at which N recorded a reply. The decisive
information is a returned acknowledgement. When N receives two replies
before sending again, all three neighbours can agree on everything
delivered to them and still need N’s own reading to tell who came first.

## A rule that needs no fitted travel time

P receives N’s payment at P receipt r with N mark m. The next direct
payment from N bears N mark n and confirms receipt of P’s mark r.
The [direct exchange](../../../../../../../service.c) returns the
last P credit that N received directly from P. Therefore the N receipt
J of that reply satisfies

    m < J ≤ n.

N had reached m when it sent the first message. P could only report r
after receiving it. N had to receive that report before acknowledging r.
If n = m+1, P knows J exactly. This proof uses local order and the two
messages. A later mark without the acknowledgement gives only another
lower bound on a P receipt.

## Can P distinguish the two walks now?

Repeat [AB and BA](README.md), registering N with one of W, P or Z before
launch in each trial. The physical addresses, priorities, signed operation
words and buyer readings agree with the originals. P sees these successive
N marks, with confirmation of the earlier P receipt on every second message
in the table.

| P receipt r | AB marks m → n | BA marks m → n |
|---|---|---|
| 28 | 31 → 32 | 31 → 32 |
| 292 | 339 → 340 | 311 → 312 |
| 556 | 619 → 620 | 619 → 620 |

Z sees the analogous table with each number increased by one. All **24**
brackets were confirmed across both walks and mounts. These are actual
direct confirmations sampled as the corresponding receipt was recorded.
They let P and Z individually establish which interval is longer under
the equal-window hypothesis, with arbitrary spacing inside N’s windows.

The [single-reader proof](../leaf_clock/README.md) uses the additional
serial service procedure. On each complete run one neighbour’s own
operations and delivered N marks locate its last issue received by N
through each fourteen-credit cut, and the N receipt accepting that issue.
The two signed books then confirm **55,308/55,308** such endpoints
(4,609 per walk, three separate registrations, two orders, two mounts).
Alternatively W plus P or W plus Z can locate the three brackets from
[unmarked finished books](../exterior_clock/PAIR.md). This uses immediate
service of a funded reply. No N receipt cut can intervene between the
triggering issue at N and that reply’s acceptance.

## Where a second possibility survives

In the [reserved test](ACK_PLAN.md) two grants overlap. Keep their order.
At each of 64 places in AB a neighbour X is ready to return a payment.
Release the next grant to D. Let X and D both pay N before N serves either
receipt. Run X first throughout, then D first throughout. This changes
the supplied schedule. Both use mounted service with the same repair, buyer payments and funding.
In ordinary alternating service, two offers in one intake follow N’s
registered priority. The competing orders here are alternatives under
the mounted permissions. They do not show two outcomes for one ordinary
intake with a fixed priority.

For example P’s receipt **8,300** bears N mark **9,543**. The following
receipt bears **9,545** and confirms 8,300. Which N entry records P’s reply?

| N lifetime receipt | P first | W first |
|---|---|---|
| 9,544 | P | W |
| 9,545 | W | P |

Both possibilities occur on both mounts. All three neighbours’ complete
operation strings, received N marks and returned confirmations agree in
these two orders. Each peer was registered in its own run. N’s payer
order distinguishes them. Each pair occupies credits eight and nine of
its window, after the seventh-credit reading. All 4,609 detector reports
and both correlations agree with the serial experiment. The original
serial order gives different delivered stamps elsewhere.

**There are 64 independent binary choices.** Before either payment both
senders have funds and different books. Exchanging their two services
changes two incoming entries at N. Both funds reach N, its own door stays
put, and it sends nothing between them. On each separate registration
N has then received the same neighbour credit, and its own count advanced
twice. The same direct acknowledgements leave N. Both buyers are served
and all four balances return to one before the next change. The disjoint
swaps therefore compose in any subset. The two extreme orders were run
natively. The other choices follow by this argument. Recovering the whole
order from the neighbours would require at least 64 additional bits. N
already records those distinctions.

Per mounting the three registrations together give 62,596 receipts
confirmed on the next payment. Both batched orders give these same counts.

| Width n−m in N receipts | Confirmed cases |
|---|---|
| 1 | 25,223 |
| 2 | 29,532 |
| 3 | 7,841 |

The checker locates N’s independent receipt inside every interval.
Width one determines J. Both answers are proven possible at the 64
selected width-two locations. The wider intervals elsewhere are bounds.
None of the counts separates time spent waiting from signal travel.
Even a unique J leaves the duration within an N interval unpriced.

## Replay

With assertions enabled, run `python3 -IBS peers.py` for the
[registered checks](peers.py) and `python3 -IBS double.py` for the
[two-reply check](double.py). The [serial](peers.json.gz) and
[overlapping](double.json.gz) archives store differences of successive
readings. With the native dependencies, run `python3 -IB peer_acquire.py`
and `python3 -IB double_acquire.py` to regenerate and compare their bytes.

## Which reading does ordinary service predict?

In [one ordinary intake](INTAKE_PLAN.md) N processes the two offers
in the order of their registered incoming slots. Let b count the
offers ahead of X. In the 64 selected pairs, N's marker before the
intake is m. Its predicted receipt for X is **m+1+b**. The physical
payers, a common intake and N's priority are premises of this prediction.
The two marks on X's book alone do not certify those premises.

We armed each pair on a separate copy of the driven preparation. An
initial empty half before the drive aligned the eligible lane without
writing a record. At the selected offers the [native replay](ordinary.py)
checked that only X and D could pay on that lane and let ordinary
service process the whole intake. It resumed the mounted drive to read
X’s next confirmation. Each mounting and traversal order gave the same
[64 results](ordinary.json). With W, Z, P priority, P is second against
W and Z first against P. Thus P's reply at 8,300 reaches N at **9,545**.

As a follow-up we reversed only N’s priority at launch, to P, Z, W.
[All 64 rankings reversed](flipped.json). P now reaches N at **9,544**.
Both directions of sender traversal still agreed. The two endpoints
seen by X and the confirmation were unchanged. The [rank check](rank.py)
matches physical payers across slot renumbering and independently locates
each X stamp in N's two incoming records.

Subtracting b gives the first credit of the intake in both trials.
N made two issues since m, the latter to X. Under the proposed price
rule of [one unit per issue](../MEMORY.md), an ordinary receipt interval p
and consecutive price t, the elapsed charge to the reply is p−2+b·t.
Thus reversing priority shifts the charge by exactly t even with the
same incoming pair. Comparing the first credit removes this specific
effect. It leaves any relay wait and propagation inside the interval
unresolved. The experiment uses ordinary service for the measured
intake only.

Run `python3 -IBS rank.py` for the archive check and
`python3 -IB ordinary.py` for the acquisitions. Each row gives X, r,
D, m, N’s two receipt codes, the two X marks N knew on receipt,
X’s next N mark and its returned acknowledgement.
