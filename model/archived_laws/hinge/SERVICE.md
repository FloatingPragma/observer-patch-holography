# Local execution of all four Hinge operations

[Free protocol](LOCAL_PROTOCOL.md) · [Signed service](signed_service.py) · [Tests](test_signed_service.py) · [Original receipts](issued/README.md) · [Replay](service_replay.py) · [Scorecard](SCORECARD.md)

**Finite consensus theorem.** Fix a feasible opening and targets, a corner tree, a finite packet horizon, a finite sequence of contacts from the issued five-cell patch and local setting policies. Use weakly fair attempts, reliable directed packet queues, atomic paired signed posts and the same random tape. Every allowed interleaving finishes. It gives identical corner decisions, settled signs, packet words by link and ordinal, and signed entries including all forwarded replies. Every event matched on two journals agrees and their causal comparisons admit a common order. No observer has to read another site's private memory.

This establishes OPH-01 on the stated implementation. It leaves the derivation of the memory rule, setting independence, gauge response and an autonomous choice of tree or schedule to their own rows. In particular, a paired contact **is** communication.

## 1 · Handoff and local progress

The [settlement proof](LOCAL_PROTOCOL.md) gives R1–R4, bounded queues, and eventual delivery of the finite packet prefix. Each home tests its own release and completion of its own sends and receipts on all three sides. Only the two participants must pass that guard before a signed post. The signed checks leave all packet registers alone. Packet progress therefore never depends on a signed post.

Cells 0 and 1 each hold a separately allocated comparison register on the five marked cells. The other three are helpers. The [issued screen](issued/README.md) calls the helpers 6, 5 and 4. The array calls them 2, 3 and 5. Every command joins 0 and 1 directly, or joins exactly one of them to a helper. A sharp axis can be chosen at that contact from the asking author's own earlier signed journal. The endpoints, sharp versus contact type, resets and order are fixed inputs. In particular the delayed D position is fixed for a replay. A changed late setting has no power to rewrite that earlier schedule.

**Local invariant.** Between commands the two records of completed operations agree, including register and pseudorandom cursor. At a direct command both apply [the same integer check](memory.py) with the one reported sign. At a helper command only the incident central cell advances. It must send a copy with port increased by four before it can start another command. The other centre still requests the old command on a link that does not involve it. Its only possible next participation is receiving the copy. That receipt supplies the axis and sign. It applies the same update exactly once. The two registers now agree again. Resets clear the predictor at a trial's first command and preserve every journal entry.

One uniform integer below the reduced probability denominator selects a reply. A certain reply consumes no random digit. For seeded replay both copies advance identical streams on processing that logical command. This is the same random variable, checked twice. No extra coin chooses a forwarded sign. This implements the stated random kernel with ideal digits and reproduces the deterministic archive with the supplied streams.

The number of pending primary posts plus pending or future copies is a nonnegative rank. Each successful signed service lowers it by one. Once both participants are ready there is exactly one enabled signed link, which stays enabled until served. Add the free rank from the [first proof](LOCAL_PROTOCOL.md). An incomplete stationary tail would leave a continuously enabled task unserved. The cyclic driver tries every link before testing for completion. A permanently withheld copy is an explicit excluded schedule. A pending signed task and a free task can commute only when both are enabled. In that case the free task cannot change a completed local prefix. The local invariant and induction on command number give the claimed unique signed projection.

## 2b · Delivery, shared order and influence

A primary post is one event written by two authors. Its copy is another event with a fixed source, ordinal and payload. On the 0–1 link every logical command appears once, directly or as a copy. The first report reaches both central listeners in at most two contacts. The named helper sees exactly its own contacts. There is no claim of flooding all first readings to the whole sphere.

Retain the dependencies of the [free service](LOCAL_PROTOCOL.md), both local readiness cuts, each participant's signed order, and primary before copy. A successful execution linearly extends them. Consequently the transitive closure is acyclic and is the [least order](../../../Lean/EventAlgebra/ObserverProtocol.lean#L127) containing them. Interleavings of independent deliveries can change a raw service trace. This theorem preserves the committed data and the specified dependencies.

A service reads only its incident registers and the supplied local program. A late choice reads the author's own earlier posts. Induction over the dependencies shows that agreeing on all input data in an event's past fixes its value. A remote choice has no effect before a path of contacts can carry it. The scheduler controls attempts only. No observer reads a failed attempt, waiting duration or scheduler tick, and the stop scan cannot change an answer. This is the causal restriction relevant to [adaptive schedules](../../../Lean/ObserverPatchHolography/Locality/AdaptiveScheduler.lean#L172). Admitting a scheduler that broadcasts a remote choice by timed delays would change the observation model.

## Check the complete comparison

The [tests](test_signed_service.py) execute the actual opening and packet handoff on both references. They exercise all delay branches, all 24 service orders on a local late-setting test, a blocked copy and a truncated header control. A four-header window on the shared channel decodes the complete current operation and reset for any concatenation of the 80 issued trial types. The test exhausts every window since each trial has at least eight headers. Three fail. The decoder applies to that menu. Arbitrary substituted axes require the agreed program.

Both 20-cell reference histories have 196,608 primary signed commands and 69,888 additional copies after 4,061 opening posts. The two local books reproduced **all 532,992 signed posts** across the two openings. The [full comparison](service_replay.py) checks the authors, port and sign at every occurrence. The [separate actuator verification](issued/README.md) checks the pulses behind those labels. The first signed post has ordinal 432 at both central observers. Their final local ordinals are 223,151 and 240,815. These are counts, with no duration assigned.

Run `python -m model.candidate_laws.hinge.service_replay` from the repository root.
