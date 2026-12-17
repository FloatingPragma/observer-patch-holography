# The reciprocal seam law

[Overview](README.md) · [Registration](candidate.py) · [Joint comparison](dynamics.py) · [Release](base/release.py) · [Charts](CHARTS.md) · [Foundations](FOUNDATIONS.md) · [Receipts](readings.json)

**Layer 1 computes the laws.** Its native observers are the cells of the sphere. Each one is an echosahedron, an icosahedral cell with twelve ports, three of which lead to its neighbours. A native observer is not conscious and does not think. It reads, compares, repairs and writes, and it always does so by one fixed repair rule, the reciprocal seam law. Stable laws of physics, a consensus spacetime and its particle content come out of the agreement of these cells.

In plain words, each cell holds a stock of zero, one or two units. Two neighbours that compare stocks both write down both numbers and even them out. A full cell and an empty one end with one unit each. If they differ by one unit, a fair bit kept in the seam between them decides who holds the extra one. Stocks carry charge, and the seam records how much charge crossed. Every cell also keeps a journal of the first reading of every cell it has heard of.

This page states the rule exactly and completely. Every number in it is declared here. [What is declared](#what-is-declared) lists them.

## Instruments

Each observer occupies one oriented twelve-port cell on the [fixed sphere](../../executable_model/README.md). A cell has thirty internal seams and three exterior gateways, one to each neighbour.

**Preparation.** A home has load zero, one or two with probabilities 1/7, 5/7 and 1/7. A prepared single has a five-level code and a held reference. Each end enrolls each gateway independently with probability 15/16, and both ends must enroll. Every home draws a ballot word. Ballots are distinct and sealed before any comparison. Offers are ordered by the two ballot words of the contact, larger first, in descending lexicographic priority. Contacts without a common end may be served in any order. An abstention makes no material measurement.

The primary service makes **one offer per mutually enrolled edge**. The endpoints jointly record the two incoming loads on each visited edge, without resolving a single's internal label. Each compares its own oriented electric reading with the negative of its peer's. A private seam stores the signed contrast and placement bit on nonzero contrast. A public comparison of the incoming loads does not read that private memory.

**Journal.** The [home journal](base/journal.py) starts with the load at the first local comparison, or the preparation seal of an isolated owner. It stores initial readings by origin. To form its next version the owner compares the previous versions available at its enrolled gateways, accepts each unseen origin once with its value and supplier, and resolves duplicate deliveries by the lowest native slot. An update that adds nothing seals the journal, and a sealed journal still answers its neighbours. By induction version r holds exactly the homes within r enrolled contacts. Every order of service gives the same journals, [proved](Consensus.lean) for every finite set of homes. Only the initial reading and enrollment enter this journal. Neither the final material nor a remote clock is inferred from its seal. Observer 0's first home reading is its own origin. Matched detector stops use that observer's counted records on the specified contacts. Dependency ranks and ballot order supply no elapsed time.

## Primary

The seven labels 0 through 6 have respective loads (0,1,1,1,1,1,2) and charges q = (0,1,1,1,0,−3,−3) in thirds of the calibrated electric unit. Label 0 is the vacancy, 1 to 3 the triplet, 4 and 5 the upper and lower of the doublet and 6 the double. These are declared inputs. A fresh blank work seam and the input reports accompany each comparison of labels a,b, loads x,y and oriented integer field E. Write d = x−y.

| Input | Material output and amplitude | Private seam |
|---|---|---|
| Equal loads | Identity with amplitude 1 | Blank |
| Absolute difference one | Each of two placements has amplitude 1/√2. The left load is floor((x+y)/2)+c. The right gets the remainder. Keep the labels or exchange them whole to agree with these loads. | (c,d), c = 0,1 |
| Absolute difference two | For each c, (4,5) has amplitude 1/2 and (5,4) has amplitude −1/2. Preserve their relative phase on the two stocks and link. | (c,d), c = 0,1 |

Every arm with outgoing labels u,v writes
`E′ = E + q(u) − q(a) = E + q(b) − q(v)`.
A whole exchange moves the full stock and its charge. Reversal swaps the two load reports, negates d and E, complements the odd-total bit and keeps the strict collar bit. The antisymmetric strict material amplitude changes sign under interchange. A common sign on a recorded input sector leaves the probabilities invariant.

Each input has a unit-norm column. Different load pairs have orthogonal public records. For fixed loads and private bit, an identity or exchange is invertible. A strict input has just one possible label pair for the recorded orientation. In every case the outgoing labels and field determine the entering field. Distinct basis columns thus have orthogonal images even across incoming fields. Extending by linearity and tracing the unobserved registers gives the [registered channel](dynamics.py). Input reports distinguish a superposition of opposed load orientations. They preserve coherences of a single within a fixed load sector on the joint apparatus. Reading or discarding its electric link may distinguish charge sectors.

**Local balancing.** Put s = x+y. The cost of the pair z,s−z is s²/2 + 2(z−s/2)². Its integer minimum is at the two nearest integers to s/2, coinciding for even s. On every sharp input each minimizer of an odd total occurs with probability 1/2 independent of d, E and internal labels. The decrease is (d²−(s mod 2)²)/2. Exactly the strict contacts decrease it by two. This supplies the directed hypotheses of [DirectedSeamRepair](../../../Lean/ObserverPatchHolography/DirectedSeamRepair.lean). Twenty of the 49 ordered stock pairs have odd total. The [finite checks](checks.py) cover all 49 pairs for fields −6 to 6 and both orientations.

**Termination of the pass.** Only the offer list is exhausted. From loads (0,1,2), visit the left link then the right. Keeping the first placement and exchanging the second leaves (0,2,1) with probability 1/4. The first link then has a strict comparison available. A further pass would require fresh work seams and is a separate intervention. On three labelled homes, reversing priority changes the final load distribution on 216 of 343 inputs.

## Electric work

The electric term of a link is E²/18. Its signed change in a comparison is (E′²−E²)/18. On a tie write j = q(b)−q(a). The mean change is j(2E+j)/36. At zero field 16 of the 20 ties have positive mean cost, with maximum 4/9. At a triplet stock beside a vacancy, refusing any positive payment at zero field would veto the exchange and destroy the fair outcome. The law allows payment on every admitted branch. An external supply sufficient to permit the write, without adding a which-label record, is a design assumption. The electric price does not give a complete work account or identify gravitational stress.

The sharp currents of the primary pass are measured changes from a zero link reference. The outward sum minus the local charge is invariant at each end. An absolute enclosed-charge reading also requires an initially balanced field or a measured subtraction. A return trial uses a fresh matched copy. The complete exchange to the receiver writes the charge difference on the route and the inverse exchange restores the field in the unpulsed electric control.

## Appointment and custody

After the pass a home can lend its stock to one neighbour for the [booked service](#booked-service). The measurement is restricted to continuously held originals and intact stationary strict pairs. A transported single loses that appointment even if it returns to its original address. This rule concerns reference access. It does not erase the stock. Each group of four homes that share one parent triangle admits at most one appointment. The central child points to child zero and each other child points to the center. The largest source ballot among mutually enrolled proposals wins the family. The seat is never reassigned to rescue failed custody. A strict pair uses its smaller-address end as the active source. A receiver holding an unrelated formed stock is protected. Both physical mouths must admit the pointed chart. Retain every refusal.

[The sphere reader](spheres.py) uses six terminal reference classes. In order from 0 these are nonsingle, stationary original, stationary strict with its stationary mate, moved original, moved strict and stationary strict with displaced mate. The appointment status fields are

| Code | Outcome |
|---|---|
| 1 | Acquired |
| 2 | No single stock |
| 3 | Passive strict partner |
| 4 | Enrollment declined |
| 5 | Ambiguous pointed frame |
| 6 | Outside the dependency certificate |
| 7 | Lost exclusive sibling reservation |
| 8 | Receiver protects a formed stock |
| 9, 10, 11 | Reference classes 3, 4, 5 respectively |

## Booked service

The service acts on the five single labels, the triplet 1 to 3 and the doublet 4,5. The two oriented spectral frames of the twelve-port cell give every port p a rank-one projector P_p on the triplet and Q_p on the doublet. Port p turns the stock by

    U_p(θ) = exp(iθH_p),   H_p = P_p − Q_p.

A trial uses the contact angle π/6. The menu has 157 trials: idle, a signed pulse of either sign at each of the twelve ports, and the 132 ordered pairs of positive pulses at two different ports.

1. Exchange the admitted stock whole over the gateway to the receiver and keep its reference at home. The receiver turns the stock into its own chart by the registered word of port pulses. A chart turn at p applies +2π/5 at p and −2π/5 at the opposite port. The 120 chart slots and their words are in [the chart certificate](CHARTS.md).
2. The receiver applies the trial. In the **raw arm** it returns the stock at once. In the **corrected arm** it first applies the inverse chart.
3. The full exchange returns the stock, and one of 24 analyzers B compares it with the held reference. The analyzers are the traceless Hermitian coordinates of the five-level code. For a total turn U and a coherent link the plus outcome has probability 1/2 + Im[conj(tr U) tr(BU)]/25. The archived detector leaves the link unread, which sets the two analyzers between labels 4 and 5 to 1/2. A formed single is read against its partner instead, on one axis for each of the two stocks.

A **clock** reads the two slow modes of the twelve-port cell at port zero. Their gap is (5−√5)/2 in native reciprocal time. The hand advances by the contact angle of every swap, chart turn and pulse, and a negative pulse runs forward to a full turn. After total angle ϑ the cosine and sine questions answer one with probabilities 1/6 + cos(φ)/(4√3) and 1/6 + sin(φ)/(4√3), φ = (5−√5)ϑ/2. Waiting advances nothing.

The [detector](detector.py) and its [pulse table](base/make_tables.py) implement separate comparison cohorts for the booked chart, held code, paired weak read, clock and coarse collar control. Different questions use separately prepared copies with the same primary history. The sharp terminal electric shot supplies its own field records. A terminal basis measurement on that copy cannot be inserted into a coherent detector trial. Byte 44 in the [row format](base/row_schema.json) is a separate coarse collar control without the two incoming load reports. It cannot demonstrate survival of an orientation phase after the primary pass.

## Cell

The [booked one-stock hand](base/hand.py) uses L/2 with L the cell graph Laplacian. Its coupling, exposures and the fixed proper rotations apply to that specific appointment. On a separate balanced binary cell comparison, attempt each internal seam at independent unit rate. Each endpoint then has expected increment (y−x)/2 for its incident attempt. The sum of the thirty drift contributions gives −L/2 on centered binary loads.

For adjacency A let X have entries 5 on the diagonal, −5 at antipodes and zero elsewhere. Set Y to 1 at distance one, −1 at distance two and zero elsewhere. The [exact integer checks](checks.py) give AX = 5Y, AY = X and (X+√5 Y)² = 20(X+√5 Y). Hence P = (X+√5 Y)/20 is the rank-three projector G/4 of the [port Gram theorem](../../../Lean/Screen/PortGramRepairBand.lean). The gap is (5−√5)/2. Sending a centered word b to bP intertwines its mean drift with −L/2. The images of all 924 balanced words span three directions. This result depends on the supplied rates. One ordered cell sweep leaks from this band with Frobenius norm 0.469602. The ordered gateway pass supplies neither independent internal attempts nor a measured spatial metric.

## Release and detection

After the pass, stocks can be released. Between readings the same whole exchange then contributes coherently, together with the electric price, and nobody chooses a stock or orders a move. The [release](base/release.py) is defined on a connected tree of enrolled contacts that carries vacancies and singles only. The exterior stays fixed and spectators are held. On contact e the exchange acts by

    S_e |a,b,E⟩ = |b,a,E + q(b) − q(a)⟩.

It conserves the charge minus the outward sum at each end, and applying it twice restores both readings. On a tree with fixed exterior the labels fix every internal link: the difference of two assignments vanishes on each leaf link, then on the rest in turn. Cycles would need further readings. No cutoff on the field is used.

One matched comparison runs a set M of contacts without common ends and reads no intermediate path:

    H_M = Σ_(all internal e) E_e²/108 + (π/4) Σ_(e in M) (I − S_e),   U_M = exp(−iH_M).

Every link pays its electric price in every comparison, spectator links included. Two comparisons of one contact with equal prices give the whole exchange S up to a phase. The rate π/4, its sign and the price 1/108 are declared.

**Order.** Take the enrolled contacts of the tree in sealed priority. Each contact joins the earliest set that comes after all earlier contacts sharing an end with it. The resulting finite list of sets is repeated. Inside a set the order of service changes nothing. Across a shared end it can change the answer. Each participant appends a release record and counts its own continuing records, a wait included. Comparisons are matched at equal counts from release. The count is relative to release and is no duration by itself.

**One contact.** For unequal labels with Δ = q(b)−q(a), put g = π/4, δ = ((E+Δ)²−E²)/216 and w² = g²+δ². The exchange has taken place at count n with probability

    P(n) = (g sin(nw)/w)².

Identical labels have no distinguishable exchange. The inventory of stocks is conserved.

**Work.** On separate copies read the squared fields and the signs ±1 of the exchanges in M. In the units of E²/18 the conserved reading of a fixed M is 6⟨H_M⟩:

    W_M = Σ_e ⟨E_e²⟩/18 + (3π/2) Σ_(e in M) (1 − ⟨S_e⟩).

A change of M changes the exchange term. W_M then refers to another comparison.

Word indices in the code follow ascending owner addresses. Link indices follow the oriented priority list. Carry all retained reports. Amplitudes add only at identical word, links and tape. Distinct tapes contribute separate probabilities when unread. No free release on residual doubles or entire cyclic boards is presumed.

**Recorded and coherent placements.** On the [Level 1 preparation](preparations.json), isolate 0–16 and put a neutral upper at 0 beside a vacancy. After a recorded tie the probability at 16 is 1/2 before and after one free contact. An unrecorded control with amplitudes (1−i)/2 and (1+i)/2 has the same sharp primary statistics but predicts 1 after one free contact. Conjugating the control predicts 0. Recording its intermediate placement restores 1/2.

In a separate prepared comparison the stocks at 0,12,16 are (0,6,0). Visit 16→12 then 0→16 with field +3 on each oriented link. Release on the same ordered tree. After two free contacts observer 0 reads label 5 with probability 0.28366961631. Omitting the second primary offer predicts 0.23660213893. The comparison uses the measured registration and a chosen launch and exterior.

**Delivery.** A prepared single beside a vacancy reaches the receiver on half the copies, including all five possible internal levels. Hold the launch of label i against the other four singles, parked in ascending order on a chain out of the launching home. The five charges add to zero, so the chain is balanced. Its links pay (23,23,23,14,14)/108 per count for the five labels, and the comparison corrects for these held phases. With this compensated reference, retaining the link and the joint [signed detector](base/delivery.py), all 904,320 probabilities are half the admitted full-transfer table. The two chart-30 arms have ranks 9 and 10 and their joint response has rank 12. Copying the internal label reduces the joint rank to 6. The isolated trial includes nonarrivals. It does not grant a booked reference to a moved stock on the sphere.

## What is declared

| Declared | Value |
|---|---|
| Stocks, loads and charges | seven labels, (0,1,1,1,1,1,2) and (0,1,1,1,0,−3,−3) thirds |
| Preparation | loads 0, 1, 2 with probabilities 1/7, 5/7, 1/7; enrollment 15/16 per end; sealed distinct ballots; one pass |
| Tie | one fair bit per odd total, kept on the seam |
| Work supply | every admitted branch is paid for |
| Release | rate π/4, price E²/108 per count, repeated order of disjoint contacts, one set per matched record |
| Booked service | generators P_p − Q_p, contact angle π/6, chart angle 2π/5, 157 trials, 24 analyzers |
| Clock of the service | L/2 on one cell, gap (5−√5)/2, advanced by contact angle |

The [registration](candidate.py) holds the same values for the code. A clock, a ruler, a unit of energy and the area of one cell are calibrations that each reading names where it uses them.
