# The local repair rule

## 01  How two neighbours come to agree

**Level Indexed Repair v0.1 / 27 December 2026 / Private research specification**

Ada and Bea live next door to each other. Each keeps a list of the sources she has heard from, directly or through a neighbour. **Ada has marked source 1. Bea has marked source 4.** How do they repair the difference?

### One simple rule

Each observer has counters and three doors. She keeps one counter in reserve. A pointer shows which door to use next. Whenever she has a spare counter, she passes one through that door and moves the pointer to the next door.

With the counter goes a copy of her list. The receiver ticks her own clock, keeps her marks and adds any she was missing. We call this transfer a payment.

### Two payments from an actual run

| Exchange | Ada's list | Bea's list |
|---|---|---|
| Before they compare | 1 | 4 |
| Bea sends 4 to Ada | 1 and 4 | 4 |
| Ada sends both marks back | 1 and 4 | 1 and 4 |

**Bea sends first.** She has a spare counter and her pointer happens to point to Ada. She needs no knowledge of Ada's list. On her third tick, Ada adds 4 beside 1 and writes down the pair.

**Ada sends back.** Her pointer happens to point to Bea. Bea adds the missing 1 on her fourth tick. Now both have reports from sources 1 and 4. Each keeps her own account of when she learned the pair.

### What kind of disagreement can this repair?

A blank means "I haven't heard from that source yet." Copying fills that gap. If Ada said a flash happened and Bea said it never happened, this rule could not decide who was right. It has no way to record a denial.

[Two neighbours' records](experiments/receipt_memory/neighbours.json) · [Run it](run.py) · [Receipt rule](service.c#L33)

## 02  What makes this law different?

**The same payment carries news, advances a clock and changes who can send next.** If Bea has only one counter, she cannot send. A payment from Ada gives her a second counter and lets her pass one on. Even if she knows every mark in the message, her clock still ticks.

### What earlier experiments taught us

Some earlier rules tried to balance what neighbours held. Two neighbours could end up with equal amounts while a useful distinction disappeared. Others kept a careful record, yet the observer who needed it could receive it too late. The repair-law survey asks a practical question. What can a particular observer still use when the next decision comes?

Here the sender never checks the neighbour's balance. In our example Ada has four counters when she sends her reply. Bea also has four just before she receives it. Ada spends one, Bea gains one, and their lists now agree. Equal amounts were never the goal.

### A question the final totals cannot answer

In a separate experiment, Ada needs to know by her 80th tick whether Bea received a particular page. We run the same network twice. We change only which payment a receiver records first when several are waiting.

| What Ada can check | First order | Reversed order |
|---|---|---|
| When she gets a page about the pair | Tick 76 | Tick 78 |
| When she gets Bea's confirmation | Tick 79 | Tick 81 |
| Does she have confirmation at tick 80? | Yes | No |

Every door carries exactly the same number of counters in both runs. Keeping the order of arrivals gives Ada an answer that the totals cannot give her. Each run tracks the particular original she received.

**Where this leaves us.** We can tell when Ada has an answer. We still need an experiment in which she can use that answer to choose between two different questions. The laboratory in sections 10 and 11 sets up both shots in advance.

[Tick 80](experiments/order/ack_readout/README.md)

## 03  The input to ordinary repair

The formal rule starts here. Each observer keeps a local book in a register. Its stock is the number of counters it holds. Its hand is the pointer. A debit means one counter sent. A credit means one received. The network, initial books and order for handling payments determine the ordinary run.

### Contact map

A home i has two registers, addressed (i,0) and (i,1). Each has its own stock, hand and journal. A register has three ordered sides k in {0,1,2}. Write N(h,k) for the working register across side k of h, or the absorbing destination S. The lanes are a scheduling convention. A working link crosses to the opposite lane. The local number of the return side may differ.

For every working link require one reciprocal link, with no parallel working links between the same registers. Every working register must have a path to S. Multiple exits may reach S. It collects stock and has no clock, page, handoff or outgoing operation. Masked collector registers are inactive.

At each receiver v, supply a priority list P[v] containing its working senders exactly once. The standard list is increasing compact sender index with unused slots padded by -1. Reversing the working entries is a different input. A change of frame has to transport the order if the two runs are intended to correspond.

### Initial records

| Input | Contract |
|---|---|
| Funding | Each working register starts with a positive integer. The standard opening uses four counters. The sink starts empty. |
| Hand | An initial side in {0,1,2} at each working register. There is no random draw during ordinary service. |
| Sources | A five-bit label mask per register. Bit i means source i has been reported. Initially each source marks one lane-0 register. |
| Readers | Ada and Bea occupy opposite ends of one direct link. Ada is observer 0. The standard link is Ada's side 1. |
| Optional apparatus | A finite sequence of legal grants and transfers may precede ordinary service. Sections 10 and 11 give the registered program. |

If every register has only one counter, no one can send a message. If the network has extra counters and no collector, it has nowhere to put the surplus at rest. The stopping proof in section 8 relies on the paths to a collector.

[Opening checks](opening.py) · [Transition code](service.c) · [Scalar reference](reference.py)

## 04  Register and journal specification

### Working memory at h

| Symbol | Meaning and initial value |
|---|---|
| s, r, L | Integer stock, next side and label mask, initialized by the opening. |
| d, c, D[k] | Total debits, incoming credits and number sent on side k. All start at zero. |
| J | Ordered local record. Version zero is the opening. Each debit or credit appends one version. |
| F[p] | First original for unordered pair p, initially absent. Ten slots in lexicographic order over source IDs 0 through 4. |
| M[A], M[B] | Latest known Ada and Bea credit marks. Both start at zero. |

An original identifies the pair, the writer and the writer's clock reading. In section 1, Ada writes (1 and 4, Ada, 3) and Bea writes (1 and 4, Bea, 4). Those are two records of the same pair. The direct exchange tracks which original was offered and whether its receipt was confirmed.

### What an observer can reconstruct

The directed contact ID is **(sender address, sender side, ordinal on that side)**. Ordinals start at one. The receiver knows the sender from its incoming priority slot. The unique reciprocal link gives the sender side. Counting arrivals on that link gives the matching ordinal. Match addresses by physical home name and lane.

The compact tape stores one byte per local event. For a debit use opcode k. For a credit use 3 plus the zero-based incoming priority slot. The byte is eight times the transmitted label mask plus the opcode. Unused capacity is outside the current prefix. At a cut the valid length is d + c. The opening has a separate representation.

**Access boundary.** The byte omits page bodies, copied clock marks and laboratory annotations. The program maintains auxiliary registers and reconstructs fields from the opening, tapes and instrument log. A pooled reconstruction may require several books. An observer has only its own entries and delivered payloads at the specified cut. A result of the analyst's reconstruction is available locally only when that access is established.

[Journal expansion](engine.py#L260) · [Matched first entries](experiments/receipt_memory/FIRST_COPY.md)

## 05  One ordinary service step

All indices below are zero based unless a contact ordinal is specified. A half-service handles one sending lane and its opposite receiving lane. It is the smallest ordinary checkpoint boundary. The code separates issues from receipts so independent computation can run in either order.

```text
lane = 0
empty = 0
while empty < 2:
    inbox = empty list per receiver
    paid = 0
    for each working h in lane:
        count = min(3, max(0, s[h] - 1))
        repeat count times:
            k = r[h]
            v = N(h,k)
            append DEBIT(k,L[h]) to J[h]
            s[h] -= 1
            d[h] += 1
            D[h,k] += 1
            r[h] = (k + 1) mod 3
            paid += 1
            if v == S: s[S] += 1
            else: enqueue (h,k,D[h,k]) at v

    for each working v in the other lane:
        for h in P[v] in priority order, ignoring padding:
            if inbox[v] contains a transfer from h:
                RECEIVE(v,h)                     # section 6

    empty = empty + 1 if paid == 0 else 0
    lane = 1 - lane
```

One visit uses at most one turn of the hand. Consequently at most one payment crosses a given working link in a half-service. A sender cannot receive in that same half. Its label mask, first pages and known marks stay fixed throughout the issue phase. A receiver can therefore read those fields directly from the sender at delivery. The compiled implementation stores a bit per issued door instead of allocating the lists above.

**Order is observable.** Different traversals of independent senders or receivers produce the same books. A different sequence within one receiver's inbox can change a first original even when all directed counts agree. Empty slots leave no record and advance no clock.

[Compiled service](service.c#L79) · [Priority intervention](experiments/order/README.md)

## 06  Receipt, authorship and direct return

A receipt is a local operation on a working link. Its incoming slot is the index of h in P[v]. In the ten-slot array a missing value is zero. A present entry packs the writer credit into the high 32 bits and the compact writer ID plus one into the low 32 bits.

```text
RECEIVE(v,h):
    append CREDIT(slot of h, L[h]) to J[v]
    s[v] += 1
    c[v] += 1
    U = union(L[v], L[h])
    if U differs from L[v] and has exactly two bits:
        p = the two source IDs in U
        require F[v,p] absent
        F[v,p] = (p, v, c[v])
    L[v] = U
    for each pair p:
        if F[v,p] absent: F[v,p] = F[h,p]

    M[v] = componentwise_max(M[v], M[h])
    if v is neither Ada nor Bea: return
    M[v,v] = c[v]                 # own reader component
    record M[v,other] at credit c[v]
    if h is not the other reader: return
    update the direct clock registers in section 7
    if v is Bea:
        offer = copy of F[Ada]    # replace all ten slots
    else:
        for each pair p with no earlier acknowledgement:
            if offer[p] present and offer[p] == F[Ada,p]:
                ack[p] = c[Ada]
```

### What the return certifies

Only a direct payment from Ada to Bea replaces the pending offer. Only a direct return can confirm it. In section 1, Ada offers the page she wrote on tick 3. Bea keeps her own first entry at tick 4. A later return confirms receipt of Ada's page at Ada's tick 6. The confirmation alone does not tell Ada when Bea made her own entry.

The offer register starts empty. A direct return needs no extra grant if an ordinary payment occurs. There is no guarantee that such a payment will occur. The absence of an acknowledgement at a cut means only that no qualifying return has yet been recorded.

[Receipt implementation](service.c#L33) · [Observer-only check](experiments/order/ack_readout/README.md)

## 07  Clocks and accessible histories

### Three different orderings

The local version counts both payments and receipts. The local clock counts only receipts. A debit retains the preceding clock reading. Contact matching orders each issue before its receipt. Local succession and matching contacts generate a causal order. Neither the engine loop count nor subtraction of two observers' credit numbers gives a travel time.

For observer 0 the opening record is its zero. At incoming credit j the normal dial displays sector j mod 3 and winding floor(j/3). The supplied probe with preparation p and orientation o is bright at exit k exactly when p + oj = k modulo 3. The implementation counts the three cube-root phases with exponents t(p + oj - k), for t = 0, 1, 2. Their squared sum is 9 in the matching case and 0 otherwise.

The calibration uses weights (1,3,9)/13, a Fourier probe and modular increment 2π/(3 ln 3) per credit. The default uses p = 0 and o = 1. Orientation 2 reverses the phase. Orientation 0 freezes it. The arithmetic implements the dial directly. Conversion to seconds or proper time is open.

### What a direct exchange carries

For a direct contact from reader h to reader v, keep the following registers. Start all numeric marks at zero. A first-door code uses side plus one, leaving zero for absence.

```text
peerDoor[v] = 1 + ((r[h] - d[h]) mod 3)
echoDoor[v] = peerDoor[h]
delivered[h] = c[h]
confirmed[v] = delivered[v]
if c[Ada] < 200 or (v == Ada and c[Ada] == 200):
    cut[v] = confirmed[v]
```

The door formula recovers the first funded side because each debit advances the hand exactly once. The reported gateway uses the side map in section 9. At each incoming credit the reader also stores the greatest foreign mark received so far, including indirect paths. The comparison exposes that list only through its confirmed prefix at the cut.

Credit 200 freezes a comparison, leaving the service running. If Ada never reaches 200 the output flags that fact and retains the available comparison. The witness list in a completed report may include later confirmations. Filter by the reader's own deadline before claiming access.

[Dial arithmetic](three_phase.py) · [Direct registers](service.c#L55) · [Report](engine.py#L369)

## 08  Stopping, determinism and restart

### Why the service stops

At committed cuts, sum all working stocks and sink stock. This sum equals initial funding plus grants made so far. Each working payment preserves one resident at the sender. A sink debit increases absorbed stock by one. Once the finite grant program ends the remaining funding is bounded.

Suppose infinitely many payments occur. Finiteness gives a sender paying infinitely often. Its cyclic hand uses every side infinitely often. A working neighbour receiving infinitely often must also send infinitely often, because its stock is bounded. Propagate that argument along a path to the sink. The sink would accumulate unbounded stock. This contradicts the funding bound.

After the last payment, two consecutive empty lanes certify that no working stock exceeds one. Every visited working register still has its resident. With stock one everywhere the opening is already quiet, even with distinct labels. Stopping proves that no surplus obligation remains. Agreement on every possible question is a separate claim.

### Two invariance statements

**Full histories.** At a fixed half-service the sending registers are disjoint from the receivers. Outgoing lists depend only on opening stock and current hand for that visit. A fixed receiver priority determines each receipt sequence. Induction fixes every subsequent book under changes in independent traversal order.

**Totals.** Compare a legal execution to a terminating one. At the first proposed excess firing of h it has already sent its terminal number of units. Every other payer has sent at most its terminal number on each door, since its door sequence is fixed. Thus h has at most its terminal stock of one. The firing is illegal. Exchanging the executions proves equal final door counts. This weaker argument permits different journals.

### Checkpoint contract

The independent queue computes terminal stocks, hands and door counts for allocation and comparison. Allocate one byte per working debit or credit, at most one billion entries. Sink arrivals take no slot. Ordinary checkpoints store opening settings, version, digest, progress, tapes and all mutable arrays at a completed half-service. An unanswered offer can survive the cut. Loading regenerates the opening, checks shapes, types, bounds and fingerprint, then resumes on the next lane. Mounted programs have no intermediate checkpoint.

[Queue](rotor.c) · [Restore](engine.py#L201) · [Local service control](experiments/local_service/README.md)

## 09  The installed twelve-port response

A payer uses one of three sides. The executable labels them with ports 0, 1 and 7 respectively. A receiver names the same contact with its own local side. The two gateway numbers need not coincide. The separate actuator below accepts twelve real commands. Ordinary payment service does not apply its matrices.

### Exact construction

Let V map executable ports to the oriented vertices of the base icosahedron. Its ordered values are (0,1,10,11,9,3,8,2,5,7,4,6). The opposite of i is the port whose vertex is 11 - V(i). Translate each face triple to port IDs with the inverse of V.

For each cyclic triple (i,j,k), set next[i,j] = k. Starting from the smallest neighbour of i and following next five times gives its oriented ring R. Let T be the list of opposites of R in the same order. Construct two zero matrices A[i] and B[i], each 13 by 13.

```text
for (matrix, cycle, step) in [(A[i], R, 1), (B[i], T, 2)]:
    for j in 0..4:
        x = cycle[j]
        y = cycle[(j + step) mod 5]
        matrix[y,x] = +1
        matrix[x,y] = -1
for j in 0..11:
    A[i][12,j] = +1
    A[i][j,12] = -1
```

For φ = (1 + √5)/2 define the generator D[i] = A[i] + φ B[i]. The response to a real command vector v is the sum of v[i] D[i] over all twelve ports. The matrices are skew-symmetric. The bracket of D[i] and D[j] equals the response to the first twelve entries of column j of D[i].

### What the tests establish

Reducing integer coefficients with φ mapped to 4 modulo 11 gives rank 12. Using φ² = 1 + φ checks all 144 ordered brackets. The change-of-chart test checks 60 proper face turns and their conjugation identities. The three gateway commands span three dimensions linearly.

Replacing command 11 by command 10 reduces rank to 11 and preserves all gateway responses. Gateway labels alone leave those instruments indistinguishable. A complete current measured on transported matter is still an open link.

[Matrix construction](ports.py) · [Proof outline](PORTS.md) · [Commuting control](experiments/spectrometer/symmetry/README.md)

## 10  Optional laboratory and optical preparation

**This apparatus supplies a program.** It spends real units under special service permissions before ordinary settlement. It sets the optical transformation, exposure, detector addresses and routes. Section 13 identifies its test mesh. All addresses in this section are compact register IDs.

### Pilot and comparator

The gate is 25571. Its payees in side order are 25592 (bank), 25574 and 25524. Add two units to each payee, another 162 to the bank and 512 to the gate. A turn means three funded payments from a named register. Each payment retains one resident.

```text
HIT((a,b), q, x, y):
    w = [a,b,0]
    subtract min(w) from all entries of w
    lo, hi = sorted(w[q], w[(q+1) mod 3])
    return lo <= x < hi and lo <= y < hi
```

Use column C = (-1,2,2). The gate pays one turn. For side k construct bit 3q + r from HIT((C[k],0),q,r,r) for q,r in {0,1,2}. The payees each pay a turn in gate-side order and return the mask on their reciprocal contact. The masks are 65, 195 and 195.

### Propagation before the two shots

At source 25556 initialize the three outgoing slots to (C[k]/3,0). Each slot stores two rational components, ordinary and plate-marked. All other slots begin at zero. Perform at most three sweeps in ascending even then ascending odd register order. Serve each register up to three available surplus units. Here transfers and receipts are immediate.

On a debit take and clear the outgoing slot. On the first debit of 25579 replace (a,b) by (0,a). At a working destination let j be the reciprocal side. Form vector u with entry -1/3 at j and 2/3 elsewhere. For each component independently, if z arrived and m is the vector of three local values, update

```text
m = m + u * (z - dot(u,m))
```

Stop on the ninth post-pilot gate receipt before mixing it. Record gate credit 12 and debit 9. Multiply the arriving pair by 243 to obtain integers x,y. The bright field (x+y,y) is (-32,-16). The dark field (x-y,0) is (0,0). Failure to reach the exposure or obtain integers aborts this protocol.

[Pilot, optical update and exposure](detector.py#L97) · [Scalar payment](payments.py)

## 11  Appointments, firing and publication

### One appointment

The private hands are at 25480, 25297, 25302 and 25299. Carry doors are 2,1,0,0. For each winding deposit one unit at the first hand, pay it once and continue with the next hand only on a carry. Appointment i starts a fresh branch after i windings, i from 0 to 80. A mail hop spends one turn, copying the bytes on the payment to the chosen neighbour. Use shortest working paths with the smallest next ID breaking ties. Private paths to the gate exclude the other digit registers.

Reserve three units per scheduled turn at its sender. Count each digit once, all private hops, two bank turns, then each payee and each public hop per publication. This adds 420 units for one publication or 750 for two. Read each digit by one turn. Mail (first side - carry door - 1) mod 3 to the gate. Read all four before firing. The first skip is digit 0 plus three times digit 1. The second is digit 2 plus three times digit 3.

### One pulse

The cursor starts at zero. After optical preparation every gate debit on side 2 advances it modulo 27, including mail and skipped payments. The pulse first spends one bank turn. Use the gate credit c and debit d at its receipt, except that shot one uses the stored address and field from section 10. The two source IDs are 25556 and the bank, respectively. Shot two uses field (243,0).

```text
if not HIT(field, 0, (c-1) mod 243, d mod 243):
    return no admission
repeat at most 81 times:
    decompose cursor = 9*q + 3*x + y into ternary digits
    k = current gate hand
    eligible = bits 3*q+x and 3*q+y both set in mask[k]
    pay once from gate through k, advancing cursor if k == 2
    if eligible and skip == 0:
        return (source, k, payee, gate debit, payee credit)
    if eligible: skip -= 1
abort if no qualifying transfer
```

Each publication collects all three payee lists, including blanks, at the gate. Check them against the shots and send identical bytes along gate to Ada, Ada to Bea and Bea to Ada. Early mode publishes after each shot, with an optional three-unit grant and turn at 25531 after the first echo. Deferred mode publishes only at the end. Reuse repeats the low skip. Dark uses the dark first field at appointment zero. Reuse and dark publish once.

[Selector and publication](detector.py#L181) · [Two-shot results](DETECTOR.md)

## 12  What the apparatus establishes

### The boundary between the program and the repair

Python produces the ordered grants and payer IDs, optical fields, clicks and public mail. A grant changes stock without ticking a clock. Each programmed payment is immediately received or absorbed. In the mounted replay the receiver slot identifies the link. Priority never reorders this fixed sequence.

The compiled executor replays the funding and transfers, writes the ordinary journal entries and checks stocks, hands, per-door counts, credits and debits against Python. It then releases the remaining work into ordinary service starting on lane 0. The queue sizes memory with the total grants available up front. The live replay makes them available only at their scheduled points. Moving deposits earlier preserves legality of the scheduled payments. After those payments the balances agree, so the totals argument of section 8 applies.

Clicks and mail are annotations from the program. The compiled replay does not derive the optical preparation independently. Each early branch has the same first sequence of delivery stamps, Ada 7, Bea 10, Ada 8. The final sequence is Ada 9, Bea 11, Ada 10. The one-credit return at Ada follows from the installed permissions.

### Does the rule need another bit?

**No.** The complete payee stamp is already in the message. In the two early arms, exclude only that second payee credit from both copies. At all 81 matched appointments these shortened reports agree across arms. A decoder that receives no side information cannot recover the two different answers where they differ.

Let d be the second gate debit. Ordinary calibration gives floor(d/3) + 5 at payee 25592 and floor(d/3) + 7 at the other two. A donor turn adds one credit at 25524 only. At that payee, keeping the stamp's parity resolves which value occurred. With each first-page class held out in turn, this recovers all 162 reports. At appointment 40 the two possible credits are 14 and 15. Extending the decoder to two extra turns would require a new test.

### The research question still open

The selectors precede the first pulse. The donor action follows the echo, but the branch is preset. No independent optical setting is chosen after that agreement. Test a repeat and a changed setting exercised on the same acknowledged prefix. On those histories seek an independently calibrated survey at fixed proper volume. A shorter report answers neither test.

[Replay](engine.py#L172) · [One-bit proof](experiments/receipt_memory/README.md)

## 13  Appendix A / Building the test networks

**Sphere size enters when building the network.** The same ordinary update runs on all the networks below. The smallest supported sphere has twenty homes. A particular laboratory can require more sites than a small sphere offers.

### Mesh recipe

Take the outward oriented triples below in order. Side k joins corner k to the next corner cyclically. Match each directed edge to its reverse.

```text
(0,1,2) (0,3,1) (0,2,4) (0,6,3) (0,4,6)
(1,5,2) (1,3,7) (1,7,5) (2,8,4) (2,5,8)
(3,6,9) (3,9,7) (4,10,6) (4,8,10) (5,7,11)
(5,11,8) (6,10,9) (7,9,11) (8,11,10) (9,10,11)
```

For each refinement, append midpoints in lexicographic order of sorted endpoint pairs. If x,y,z bisect ab,bc,ca, the children of (a,b,c) in order are (a,x,z), (b,y,x), (c,z,y), (x,y,z). At depth n there are 20 times 4ⁿ homes. The ordinary opening settled at all six whole levels 0 through 5, from 20 to 20,480 homes. Section 1 uses the smallest whole sphere with placement 12. The separate Level 202 test uses 3,226 named triangles with an absorbing edge. It makes no claim about the exterior.

Compact register 2i + l crosses to 2j + 1 - l on neighbour j. Reserve 2N as sink for N compact homes. Preserve physical triangle names as decimal strings. Ada is 0/0. Bea is across side 1 in lane 1, at 5/1 on the base and 3/1 otherwise. Her compact index on the patch is 5. The laboratory of sections 10 and 11 uses whole Level 5, placement 3.

### Reproducible opening

Using NumPy 2.3.5, initialize default_rng with placement 1 unless specified. Draw five distinct faces with choice(20,5,replace=False), then five uniform fractions with random(5). On whole screens take each face times 4ⁿ plus the floor of its fraction times 4ⁿ. On the patch consume both draws before choice(N,5,replace=False). Assign lane-0 bits 1,2,4,8,16 in order. Muting replaces only 16 by zero.

Protect reader and source homes. Both lanes of remaining compact homes i with i mod 257 = 139 collect. If none collect, take the last unprotected home. Redirect collector and exterior arrivals to S. Use independent default_rng(1477).integers(3,size=2*N+1,dtype=int32) for all hands. Working stock defaults to four. Total opening funding must fit signed 32 bits.

[Oriented mesh](screen.py) · [Patch digest and opening](opening.py) · [Seven runs](experiments/receipt_memory/network_sizes.json)

## 14  Appendix B / Reproduce the specification

Use the directory containing this document's Markdown source. Python 3.10 or newer, NumPy and a C11 compiler named cc are required. The reference checks used Python 3.13.7 and NumPy 2.3.5. Run without Python's optimization flag so assertions remain enabled.

```sh
python3 -B run.py --level 0 --placement 12 --journal Ada
python3 -B run.py --level 0 --placement 12 --journal Bea
python3 -B run.py --level 4 --placement 1
python3 -B run.py --level 4 --placement 1 --reverse-priority
python3 -B run.py --level 202 --journal Ada
python3 -B run.py --detector early --appointment 40 --donor
python3 -B verify.py --full
python3 -B experiments/receipt_memory/first_copy.py --verify
python3 -B experiments/receipt_memory/check.py --verify
```

### Acceptance checks

| Opening or operation | Expected reading |
|---|---|
| Whole Level 0, ordinary | 3,184 payments. The 3,070 working contacts match at both ends. |
| Whole Level 1, ordinary | 77,492 payments. Reversing independent work preserves the full digest. |
| Whole Level 4, placement 1 | For pair 0,1 Ada has a page at 76 and confirmation at 79. Reversing priorities changes the original and gives 78 and 81. |
| Bounded 202, ordinary | 6,643,230 payments. Bea records pair 0,4 at tick 64. Ada receives confirmation at tick 65. |
| Laboratory, early, appointment 40 | Door 2, gate debit 21. Payee 25524 reads 14 without the donor and 15 with it. |
| Laboratory census | Each of nine early first pages leaves second-door multiplicities 1,4,4. A probability claim needs a justified appointment distribution. |

For section 1, match Bea's entry 5 to Ada's 6, then Ada's 7 to Bea's 7. These are journal versions. The packet masks 16 and 18 mean source 4 and sources 1 and 4 respectively. With --mute-fifth the payments still occur and the pair disappears.

Verification uses the bundled comparison targets. The full option verifies eleven ordinary histories and settles the early-mail donor at appointment 40. To enumerate the laboratory branches through their final echo use `python3 -B detector.py --donor`.

**Scope of the evidence.** The model supplies the mesh, funding, priorities, clock calibration and laboratory. It establishes finite contacts, agreement on identified receipts and specific consequences of those choices. Identifying physical charge, a particle species, quantum conditioning, proper time, volume and gravitational response still requires independent comparisons on the same histories.

[Runner](run.py) · [Verification](verify.py) · [Scorecard and open comparisons](SCORECARD.md)
