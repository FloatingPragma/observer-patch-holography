# Eager replies give U the same two answers

**2a and 2b · a control on [G and the other commands](../MIX.md).**
On opening 1, B can pay H as its **third ordinary payment after P2**.
H can send that unit onward to V in its next ordinary dispatch. B receives
nothing at S2. It needs no signal that S2 has ended. U still reads 01 at
P3 and S3, using 1 for a payment from C in the same intake.

This is a different mounted implementation of the preset commands. Across
the 576 native arms below, all **1,152 later answers** and even U's full
signed books agree with the earlier [jointly released programs](../RUN.md).
H and V can distinguish the implementations. A second scheduling control
changes the order U records on its own receipt clock while preserving the
two answers.

## Which opportunity is supplied

Use the [four openings and six panels](../RUN.md), labels off, with the
same preannounced programs of one to three commands and the [V,P
readers](../ENVELOPES.md). On Level 5, U is 2034, B is 2036, H is 1995,
V is 1998, W is 2032 and P is 2045. On both bounded Level 202 placements
they are 65180, 65176, 65165, 65166, 65178 and 65157 respectively.

Keep the opening through S1, the ordinary alternating lanes, and the two
ordinary half-services through the next P in every command. The laboratory
mounts the next two lanes. It supplies caps, the two local mark instruments,
and permission to insert jobs during the second mounted lane before the
next ordinary lane can start. In each mounted lane it lists ordinary jobs
in the [original order](../native_orders.py) respecting each payer's
order and each receiver's priority. Jobs inserted on a new contact are
separate permissions. Each one calls the same native payment operation,
including its receipt and mark updates. The mount never grants funds or
selects a payee. No test asks whether all seven stations have reached a
common cut before a reply.

This retains the [reference service's](../../../SPEC.md) lane structure
and a supplied serialization of mounted jobs. It does not derive command
selection, local instrumentation or a fully asynchronous service from
ordinary release. The command must be known before the capped dispatch.
In particular the eager version does not give the [late choice](../LATE.md)
between J and G after identical intakes.

## The local rules

Write k for the targeted S number, starting at 2. Count contacts from
enrollment. A lowercase letter means an issue and an uppercase one a
receipt. For example, at B, c pays C and C is a receipt from C. Each site
has its own exterior contact e. Use the [two delivered readings](../ENVELOPES.md)
at their receiving stations.

* **B on G.** At the kth c, put X(i) equal to the number of C receipts
  before the ith c, plus 1 minus i. Read x = X(k) and
  y = 3k − 2 − X(2) − m, where m is B's latest delivered V credit.
  Allow two payments in this dispatch. Allow the third if x = y = 1.
  If x = y = 0, pay immediately on C's receipt after the two payments.
* **W on G.** Allow one payment in the capped dispatch. At the later
  of W's kth C and kth D receipts, read W's latest delivered P credit n.
  Pay immediately if (3k − 1 − n)/3 equals 1.
* **Other commands.** On T or J cap B at two and pay on its subsequent
  C receipt. On L or J cap W at one and pay at the same W mark if D
  arrived after W's kth e. Leave the other dispatches ordinary.
* **Relays.** H's exterior issue precedes its payment to V. A payment
  from B in the even dispatch funds ordinary service at H. For a later
  payment from B, H issues immediately once its own kth e has been made.
  C pays immediately on the extra W contact. C has already made its kth
  payment to W since that receipt belongs to W's test.

Thus B and W use remote credits only as carried in their **own** local
fields. Neither reads a live counterparty book. H need only check its own
issue order. Neither relay asks U or V whether an intake ended. The code
constructs the ordinary even list with room for B's possible third job.
Deleting that job on refusal preserves the relative order of all remaining
jobs. The next lane list uses the actual balances after the dispatch.

## Why this works

On the [four reports](../ORDERS.md#derivation), B holds 2+x available jobs
after P. Its first two go to C and outside. At the next ordinary intake
it receives one from C exactly for x = 0. W always has its single capped
payment and receives C and possibly D in the subsequent intake.

| x,y | B's payment to H on G | W's payment to C on G | Output |
| --- | --- | --- | --- |
| 00 | On the new C receipt | None | 00 |
| 01 | None | None | 01 |
| 10 | None | On W's local mark | 11 |
| 11 | Third job after P | On W's local mark | 10 |

The last row removes the silent release. B has the third job already.
Advancing it adds one unit to H before the ordinary odd dispatch. H was
going to pay its exterior contact once. The next door leads to V and H
can pay both within the ordinary limit of three. V has no ordinary issue
in that lane. On 00 the B payment can only occur after C pays. H can now
use that payment on the same next door after its own exterior issue.
For either timing, V has the same additional unit before the next even
dispatch.

Similarly the W payment goes to C after C's last ordinary issue to W.
Its next door leads to U. There is no intervening issue by U, so this
arrival remains in the same uninterrupted receipt block as S. Its order
within that block can change. The two routes use disjoint buyers. The
same argument applies to each route enabled by T, J or L. These changes
preserve the net transfers and the ordered list of outgoing doors at
each buyer. At the next dispatch all seven balances and doors agree with
the joint implementation. The next two ordinary P and S answers after
the program follow from the same report.

This argument assumes the readers continue to return the indicated bits.
Equality of outgoing doors alone cannot justify that assumption for
carried marks. The native check makes every live G decision before
consulting the forecast and verifies the readings on all 432 uses,
including after earlier eager replies. The result concerns these
preparations and serializations.

## Two measurements that distinguish schedules

**H's local order.** On opening 1 with G alone, compare the second B
receipt with H's second exterior issue. In every panel the receipt
follows the issue under joint release and precedes it under eager
permission. Among all 576 programs, the following books differ from the
jointly released archive through the issue block after P6.

| Changed among the fourteen archived books | Arms |
| --- | ---: |
| None | 210 |
| H alone | 32 |
| V alone | 258 |
| H and V | 76 |

Every signed door count agrees. The comparison of outside books is
limited to the seven archived neighbors. No claim of equality is made
for unrecorded payloads or all later marks.

**U's own clock.** Repeat G alone on all 24 panel and opening choices.
In the ordinary odd list defer the S to U payment and every job that
depends on it by payer or recipient order. Keep the original relative
order within each of the two lists. No deferred job has an ordinary
successor left in the earlier list, so every ordinary priority is
respected. Insert the eager replies by exactly the same rules.

On openings 1 and 14 in all six panels U's **credits 6 and 7** now read
C then S, where the first order and the joint implementation both read
S then C. The P3,S3 answers remain 01 and 00 respectively. All 48 later
answers agree in this control. The co-receipt prediction therefore
survives a change of order that U can actually distinguish.

## Replay

Run `python3 -IB eager.py` in this directory with NumPy and a C compiler.
For a separate directory append the path to the parent commands folder.
The [replay](eager.py) imports the same opening, chart, reader placement,
archive checks and native calls as [stamps.py](../stamps.py). It reads no
archived stop positions to authorize payment. It compares the live signed
books with the hashed archive and tests each final seven-buyer report
directly on the native counters and hands as a control. Those final checks
do not make new purchases. It also checks the later two answers from U's
signed book alone, with no scheduler index used as elapsed time.
