# Reciprocal Seam

[Overview](README.md) · [Registration](candidate.py) · [Joint comparison](dynamics.py) · [Sharp reader](sharp.py) · [Receipts](readings.json)

## Instruments

Each observer occupies one oriented twelve-port cell on the [fixed federation](../../executable_model/README.md). A cell has thirty internal seams and three exterior gateways. Use the [reference preparation](../reciprocal_seam/SPEC.md#material-repair-and-booked-measurements) and its sealed ballots. A home has load zero, one or two with probabilities 1/7, 5/7 and 1/7. A prepared single has a five-level code and held reference. Each end enrolls each gateway with probability 15/16. Both ends must enroll. Order contacts by the two ballot words, larger first, in descending lexicographic priority. Disjoint operations respect the same local order. An abstention makes no material measurement.

The primary service makes **one offer per mutually enrolled edge**. The endpoints jointly record the two incoming loads on each visited edge, without resolving a single's internal label. Each compares its own oriented electric reading with the negative of its peer's. A private seam stores the signed contrast and placement bit on nonzero contrast. A public comparison of the incoming loads does not read that private memory.

The [home journal](../reciprocal_seam/engine.py) starts with the load at the first local comparison, or the preparation seal of an isolated owner. It stores initial readings by origin. At each local version the owner compares the previous versions available at its enrolled gateways, accepts each unseen origin once, resolves duplicate deliveries by native slot and seals after an empty update. Only the initial reading and enrollment enter this journal. Neither the final material nor a remote clock is inferred from its seal. Observer 0's first home reading is its own origin. Matched detector stops use that observer's counted records on the specified contacts. Dependency ranks and ballot order supply no elapsed time.

## Primary

The seven labels 0 through 6 have respective loads (0,1,1,1,1,1,2) and charges q = (0,1,1,1,0,−3,−3) in thirds of the calibrated electric unit. These are declared inputs. A fresh blank work seam and the input reports accompany each comparison of labels a,b, loads x,y and oriented integer field E. Write d = x−y.

| Input | Material output and amplitude | Private seam |
|---|---|---|
| Equal loads | Identity with amplitude 1 | Blank |
| Absolute difference one | Each of two placements has amplitude 1/√2. The left load is floor((x+y)/2)+c. The right gets the remainder. Keep the labels or exchange them whole to agree with these loads. | (c,d), c = 0,1 |
| Absolute difference two | For each c, (4,5) has amplitude 1/2 and (5,4) has amplitude −1/2. Preserve their relative phase on the two stocks and link. | (c,d), c = 0,1 |

Every arm with outgoing labels u,v writes
`E′ = E + q(u) − q(a) = E + q(b) − q(v)`.
A whole exchange moves the full stock and its charge. Reversal swaps the two load reports, negates d and E, complements the odd-total bit and keeps the strict collar bit. The antisymmetric strict material amplitude changes sign under interchange. A common sign on a recorded input sector leaves the probabilities invariant.

Each input has a unit-norm column. Different load pairs have orthogonal public records. For fixed loads and private bit, an identity or exchange is invertible. A strict input has just one possible label pair for the recorded orientation. In every case the outgoing labels and field determine the entering field. Distinct basis columns thus have orthogonal images even across incoming fields. Extending by linearity and tracing the unobserved registers gives the [registered channel](dynamics.py). Input reports distinguish a superposition of opposed load orientations. They preserve coherences of a single within a fixed load sector on the joint apparatus. Reading or discarding its electric link may distinguish charge sectors.

**Local balancing.** Put s = x+y. The cost of the pair z,s−z is s²/2 + 2(z−s/2)². Its integer minimum is at the two nearest integers to s/2, coinciding for even s. On every sharp input each minimizer of an odd total occurs with probability 1/2 independent of d, E and internal labels. The decrease is (d²−(s mod 2)²)/2. Exactly the strict contacts decrease it by two. This supplies the directed hypotheses of [DirectedSeamRepair](../../../Lean/ObserverPatchHolography/DirectedSeamRepair.lean). Twenty of 49 ordered stock pairs have odd total. Those are precisely the completed columns whose placement laws change relative to [v4](../reciprocal_seam_v4/SPEC.md). The [finite checks](checks.py) cover all 49 pairs for fields −6 to 6 and both orientations. Changing a deterministic odd placement to a fair one requires changing every such column.

**Termination of the pass.** Only the offer list is exhausted. From loads (0,1,2), visit the left link then the right. Keeping the first placement and exchanging the second leaves (0,2,1) with probability 1/4. The first link then has a strict comparison available. A further pass would require fresh work seams and is a separate intervention. On three labelled homes, reversing priority changes the final load distribution on 216 of 343 inputs.

## Electric work

The signed change of the electric term on a link is (E′²−E²)/18 in the [release convention](../reciprocal_seam_v4/dynamics.py). On a tie write j = q(b)−q(a). The mean change is j(2E+j)/36. At zero field 16 of the 20 ties have positive mean cost, with maximum 4/9. At a colour beside a vacancy, refusing any positive payment at zero field would veto the exchange and destroy the fair outcome. The law allows payment on every admitted branch. An external supply sufficient to permit the write, without adding a which-label record, is a design assumption. The electric price does not give a complete work account or identify gravitational stress.

Primary sharp-cohort currents are measured changes from a zero link reference. The outward sum minus the local charge is invariant at each end. An absolute enclosed-charge reading also requires an initially balanced field or a measured subtraction. A return trial uses a fresh matched copy. The complete exchange to the receiver writes the charge difference on the route and the inverse exchange restores the field in the unpulsed electric control.

## Appointment and custody

The [sibling measurement](../reciprocal_seam/SPEC.md#material-repair-and-booked-measurements) is restricted to continuously held originals and intact stationary strict pairs. A transported single loses that appointment even if it returns to its original address. This rule concerns reference access. It does not erase the stock. For sibling proposals the central child points to child zero and each other child points to the center. The largest source ballot among mutually enrolled proposals wins the family. The seat is never reassigned to rescue failed custody. A strict pair uses its smaller-address end as the active source. A receiver holding an unrelated formed stock is protected. Both physical mouths must admit the pointed chart. Retain every refusal.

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

The [detector](detector.py) and [pulse table](../reciprocal_seam/coupled/make_tables.py) implement separate comparison cohorts for the booked chart, held code, paired weak read, clock and coarse collar control. The sharp terminal electric shot supplies its own field records. A terminal basis measurement on that copy cannot be inserted into a coherent detector trial. Byte 44 in the [row format](../reciprocal_seam/coupled/row_schema.json) is a separate coarse collar control without the two incoming load reports. It cannot demonstrate survival of an orientation phase after the v5 primary.

## Cell

The [booked one-stock hand](../reciprocal_seam_v4/booked_hand.py) uses L/2 with L the cell graph Laplacian. Its coupling, exposures and the fixed proper rotations apply to that specific appointment. On a separate balanced binary cell comparison, attempt each internal seam at independent unit rate. Each endpoint then has expected increment (y−x)/2 for its incident attempt. The sum of the thirty drift contributions gives −L/2 on centered binary loads.

For adjacency A let X have entries 5 on the diagonal, −5 at antipodes and zero elsewhere. Set Y to 1 at distance one, −1 at distance two and zero elsewhere. The [exact integer checks](checks.py) give AX = 5Y, AY = X and (X+√5 Y)² = 20(X+√5 Y). Hence P = (X+√5 Y)/20 is the rank-three projector G/4 of the [port Gram theorem](../../../Lean/Screen/PortGramRepairBand.lean). The gap is (5−√5)/2. Sending a centered word b to bP intertwines its mean drift with −L/2. The images of all 924 balanced words span three directions. This result depends on the supplied rates. One ordered cell sweep leaks from this band with Frobenius norm 0.469602. The ordered gateway pass supplies neither independent internal attempts nor a measured spatial metric.

## Release and detection

Use the [finite tree evolution](../reciprocal_seam_v4/SPEC.md#the-local-comparison) on vacancies and singles with a common fixed exterior. Word indices follow ascending owner addresses. Link indices follow the oriented priority list. An active disjoint layer uses π/4 times the sum of identity minus flux-dressed swaps, plus the sum of squared internal fluxes divided by 108 on all links. Exponentiate for one matched comparison, without reading the intermediate path. Carry all retained reports. Amplitudes add only at identical word, links and tape. Distinct tapes contribute separate probabilities when unread. No free release on residual doubles or entire cyclic boards is presumed.

On the [Level 1 preparation](preparations.json), isolate 0–16 and put a neutral upper at 0 beside a vacancy. After a recorded tie the probability at 16 is 1/2 before and after one free contact. An unrecorded control with amplitudes (1−i)/2 and (1+i)/2 has the same sharp primary statistics but predicts 1 after one free contact. Conjugating the control predicts 0. Recording its intermediate placement restores 1/2.

In a separate prepared comparison the stocks at 0,12,16 are (0,6,0). Visit 16→12 then 0→16 with field +3 on each oriented link. Release on the same ordered tree. After two free contacts observer 0 reads label 5 with probability 0.28366961631. Omitting the second primary offer predicts 0.23660213893. The comparison uses the measured registration and a chosen launch and exterior.

A prepared single beside a vacancy reaches the receiver on half the copies, including all five possible internal levels. With a compensated held reference, retaining the link and the joint [signed detector](../reciprocal_seam_v4/delivery.py), all 904,320 probabilities are half the admitted full-transfer table. The two chart-30 arms have ranks 9 and 10 and their joint response has rank 12. Copying the internal label reduces the joint rank to 6. The isolated trial includes nonarrivals. It does not grant a booked reference to a moved stock on the sphere.
