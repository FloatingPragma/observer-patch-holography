# What did X learn on its second receipt?

**2a and 2b · Level-indexed repair v0.1.** X can tell whether two matched junction products agree, using **only its own first sign and second incoming stamp**. The ordinary payment words of X and J gave no such distinction. One fixed five-unit purchase suffices. No operator reads a sign to choose a route after the release.

J gets no further receipt. Its original three signs remain in its book. Pooling J's product with X's comparison correctly predicts the product on a separately prepared N release for **384 of 384** instructions. This is a test of memory and access. It does not erase a record or measure two alternative releases on one copy.

## Apparatus and readings

Use [the three facing pairs](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/README.md). Fix one placement and one gate order. Before preparing anything, [register](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/after/request/register.py) the unused writer E and the nearby outlet X as the two observers whose credit marks the [native service](../../../../service.c#L32) propagates. Their physical doors and priorities stay fixed. X is called r in [the file](books.json.gz). The other four columns identify the gate G, partners V and U and junction J.

| Placement, gates | E | X | G | V | U | J |
|---|---:|---:|---:|---:|---:|---:|
| Complete Level 4, straight | 1552 | 1565 | 1556 | 1563 | 1566 | 1028 |
| Complete Level 4, turned | 100 | 17 | 114 | 21 | 22 | 1028 |
| Bounded Level 202, straight | 32674380 | 32674417 | 32674378 | 32674421 | 32674422 | 32674306 |
| Bounded Level 202, turned | 33360920 | 33363993 | 33360924 | 33360901 | 33363970 | 32674306 |

The two bounded placements use widths 5 and 6 and opposite traversal senses in the [original books](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/books.json.gz). The new acquisition runs **both** traversals on every placement. A reversal here changes the order of processing independent senders, with the same local history for each reader.

1. Prepare one [instruction](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/device.py) and release Z, setting 0. Wait for settlement. Every archived local payment word agrees with the original release. X has one receipt. Call its sign $u$, with mask 3 positive and 7 negative. J has three, with product $z$.
2. Grant G, V and U respectively **3, 1, 1**. Run ordinary service to settlement. Let $b$ be the greatest E credit conveyed to X by its second receipt, zero if none. On this preparation $b$ is zero or one. A third receipt with stamp two on the turned collars comes too late to affect this question.
3. X reports $p=u(-1)^b$. Predict $n=zp$ for J on the matched setting 7. A comparison between X and J is supplied for this prediction. X's decision whether the products differ needs no communication with J. All dates are receipt numbers on the named book.

The [pair program](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/device.py) explains what the detector tests. E pays its relay with mask 5 before receiving its first credit for a positive sign, with mask 7 after receiving it for a negative sign. Only the latter payment propagates credit one. The unused relay sends to G after G has already paid V. Thus G can remember the credit without it reaching X on its first receipt. The fixed purchase opens a further path from G via V and U to X. The measured stamp at X agrees with the unused writer's minus bit in every case.

For straight gates the unused instruction on A differs from U by the parity of the three splits. For turned gates the selected splits are $(i\oplus j\oplus k,k,i)$ from original splits $(i,j,k)$. Their parity is $j$, the unused split on B. Thus $p$ is exactly the sign change from flipping all three detector choices. The purchase exposes information already in the preparation. Direct access to E's own earlier word would also reveal its sign.

## How sensitive is the result?

With all first signs positive, compare zero split to split 1 straight or original split 2 turned. Before the purchase both X books agree. **Only 311** among the tested grants separates these controls at X. Giving 221 or 401 spends the same five units. Giving 211, 301 or 310 removes one unit. For every one of these five controls the two resulting X words and all incoming stamps agree, even where another payment arrives. These controls do not establish global minimal cost.

Use the supplied [enrollment](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/device.py), equally weighting both poles of the indicated output axis. Inputs for Z, M and N are 0, 4, 7 straight and 0, 1, 2 turned.

| Balanced pool | $p=-1$ | $p=+1$ |
|---|---:|---:|
| Z | 48 | 16 |
| M | 32 | 32 |
| N | 48 | 16 |

Guess Z on minus and M on plus. X alone achieves **80/128** on Z against M, the [full instruction limit](../SEPARATE.md). The bare X and J payment words together give 64/128, as does the stamp alone. Repeated tickets are census weights. These counts have no sampling error attached.

## Can all grants arrive at the start?

Yes for the comparison at X. [Start another copy](opening.py) at the end of the mounted preparation. Give two units to each U and add the same 311 grants **before any release payment**. Use ordinary service until settlement. The [new books](opening.json.gz) store changed words relative to the matched Z release and the complete registered replies and J word. Across all 384 trials X's entire payment word and incoming stamps agree with the two-stage experiment. The same five controls fail to separate the matched pair at X.

**J sees the difference.** On complete Level 4 and both straight collars its word agrees exactly with direct Z. On both turned collars, if the direct incoming signs would be $(A,B,C)$, the new ones are $(-1,A,C)$. In particular the product changes on 32 of 64 trials on each. The sign B is lost there. For example with original split zero and A and C positive either B gives the same new J word. But B is precisely X's first sign $u$. Use $(A,u,C)$ to reconstruct the direct triple before multiplying by $p$. This restores all 384 matched N predictions in an uninterrupted release with no intervention after launch.

These are two preparations with different funding dates. An earlier grant can change what reaches J. Neither experiment removes anything from J's book. The next claim about arbitrary future comparisons starts at **settled direct Z**.

## An exact limit on later comparisons

Keep this registration, the settled Z release and one draw. Allow the exterior readers including J and X, and even E, to consult their histories. Keep the other 38 private histories, control log and enrollment labels inaccessible. Later commands may depend on the accessible histories with common randomness. The complete information in this experiment is equivalent to $(y,p)$, where $y$ is J's ordered triple of signs.

To see sufficiency, couple two programs with the same $(y,p)$.

* The [replay](check.py) checks all 16 classes. At fixed $y$ all exterior books agree, including contacts. The first two branches reach J in order B,A on Level 4 and A,B on the collars. At fixed $(y,p)$ E's bit and its local record are fixed too.
* In the [preparation](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/acquire.py), exchanging two writing payments leaves their final counts and hands unchanged. There are no pair pages yet. Only E among the registered readers receives credit. Where its first stamp travels is fixed by its bit. The first G payment precedes the unused relay payment, so the stamp cannot affect the direct outgoing Z signal.
* On release the stock and hand schedule is independent of all payloads. The U signs determine what the exterior receives. U and V exchange the U mask into a 5 or 7 at V, then send back 7. No private pair page is created there. All 39 private masks finish at 7, with identical counts at each site across programs, checked from the original books. Exterior pair pages and propagated stamps agree by the same ordered deliveries. No hidden word is consulted by the [subsequent service](../../../../service.c).
* From here the next permitted command, payment and visible update agree inductively, for any continuation within the service and storage limits. Conversely the fixed purchase and comparison recover $(y,p)$.

At fixed $y$ both balanced Z and N give two tickets for plus and six for minus. No such continuation can improve **64/128** for Z against N. Letting another private reader consult its own earlier word changes this conclusion. The [three-operator apparatus](../PREFIX.md) does exactly that.

The [other single release](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/letters/release/README.md) registers the active writer on C. That receiver can recover M on straight gates. Its registration differs from this one. The two sets of replies cannot simply be concatenated on a single draw.

**Before the first issue the conclusion changes.** [Starting with N](ACCESS.md) lets X and Y reach 72/128 on Z versus N with the same registered writer. With the active C writer the Z versus M tie instead survives every allowed choice by exterior readers.

## A calibration consequence

Give Alice the marked comparison and Bob, on fresh copies, **only** the ordinary M product at setting 4. For Z and N poles of sign $s$, the marked question returns $(z,n)=(s,s)$ on 8 tickets. On the remaining 24 it returns $(s,-s)$ on Z and $(-s,s)$ on N. On either pole M returns $-s$ on 24 of 32. At fixed $(z,n)$ the four possible $y$ are uniform. The marked replies are recovered by drawing this fair orientation and using the common conditional rule above.

This is exactly the [four-pole bound and attaining constructions](../REFIT.md), with M and N exchanged. If equivalent balanced Z and N pools require the same density, the least worst total variation error on these two questions is $(4-\sqrt{14})/16$ in unrestricted finite quantum dimension and $1/16$ in finite classical memory. This excludes a particular identification of preparations at zero error. A model keeping the instruction can give every answer. The conclusion depends on which comparisons are available, including the restriction on the separate M experiment.

Run `python3 -IBS check.py` in this directory for the offline checks. Run `python -IB acquire.py` in the model environment to regenerate and compare the uncompressed archive. Run `python -IB opening.py` for the independent single release. The [acquisition](acquire.py) tests both service traversals, settlement, balanced payments, stock conservation including grants, original words and equality of every new payment suffix across the programs at each dose. The first recording option requires an absent archive. Registration, writer schedules, grants, comparative access and ticket weights are supplied. Deriving their physical availability and the law of preparation frequencies remains open.
