# Two surplus units carry one sign. Which observer can tell?

On the Level 202 chart of **level-indexed repair v0.1**, two grants at one station bring the whole signed change and the only payable task together at two successive stations. One grant cannot do this on the same meter. A different signed release and a neutral release can give **identical records everywhere outside the two launch stations**, even on repeated returns. One deliberately placed grant breaks that ambiguity. The final law remains open.

The sign is a [calibrated inventory modulo three](../CLASSIFICATION.md). These are prepared experiments. They establish neither an electric coupling nor a particle species. [Questions and predictions in order](PAIR_PLAN.md)

[Two signs at one receiver](JUNCTION.md) puts both signs through a common junction. An independent reference distinguishes the launch settings. The same comparison changes when a grant waits for the first return.

## 2a · Where the sign meets the work

Let W have stock coefficient \(q\) and T have coefficient \(s=-q=2q\) modulo three. On the first guide, W is 32674326, A is 32674325 and T is 32674330. Each of the two six-contact rings below starts with one resident per station except C, which starts empty. Letters denote register addresses. Their initial payment directions are given by the arrows, with W starting at A and A starting at W.

```text
W pays A, B, C in order. A pays W, T, K in order.
B → I → J → K → A
T → D → F → C → W
```

Compare each local inventory with its own cold opening. A payment to a station V moves its coefficient \(q_V\) from the payer's account to V's, including the payer's change of ready door. The observers can pair both journal entries. Independently, at W, A, C and T they challenge all three tasks on disposable copies at every paid cut. The [local prices](../circulation/repetition/README.md) recover both the holding and the next door. The cuts are laboratory comparisons. The counts below measure payments, without a conversion to elapsed proper time.

Give W two grants together. W pays A and B. A returns one payment to W. That return clears W's signed change and leaves \(s\) at A. W fills the vacancy at C. The other route through B, I, J and K brings a second receipt to A. **The sign waited at A for the work.** At the eighth payment A can spend one unit, and at the ninth A pays T. Now T can spend one unit and holds the whole sign. No further grant entered the flight. Removing J's resident leaves the sign at A with no free task.

| Grants | Signed changes at T's first receipt, by address | Total |
|---|---|---|
| Two at W | T holds s | s |
| One at W | W and T each hold s | q |
| One each at W and C | W and T each hold s | q |
| Two at C | W, C and T each hold s | 0 |

All four give the same journals outside W and C through this receipt. T sees exactly the same payer and can spend the same amount. A blank gives no payments. There were 27 placements, 15 with positive W and 12 with negative W. Both receiving priorities and two placements of the distant receiver give 108 settings and 648 openings including the blank and the missing resident.

## 1 · The minimum on this meter

Start at any of the 36 nonzero stock coefficients with one resident and add the entire release there. Other working registers start with zero or one resident. Allow any ready doors, no other funding and ordinary unmarked payment. Require the whole nonzero change at a different station V with the only free task, measured between completed payments. The [one-surplus exclusion](second/extension/MEETING.md) covers every length of flight. The two-grant construction attains the next possible size.

For two grants, suppose at most eight payments suffice. W must end with one resident. Each of its neighbours has coefficient zero. Clearing W requires its number of receipts to equal one modulo three. Its issues exceed its receipts by two. Four receipts would already cost ten payments, so W receives once and pays each neighbour once. Call the returning neighbour A and the other two B and C for this argument.

Delete the four payments incident to W. In the remaining directed graph of payments, only B and C can have more issues than receipts. Each got one unit from W. A returned its unit, and ordinary repair never spends a station's last resident. A route from B or C to A avoiding W takes at least four payments. The chart is bipartite and the six second neighbours through W's three doors are distinct.

* If V is A, it needs net inflow in this graph. Following incoming edges back must reach B or C. This uses all four remaining payments.
* Otherwise A has to pay another station X of nonzero coefficient to cancel its payment to W. No route from B or C into A can leave room for that extra issue. Consider all stations with a directed path to A, including A itself. They have no incoming edge from outside and none has positive net outflow. Hence all balance and no edge leaves the set. X is in it. X is on W's lane, so it received nothing directly from W. It cannot be V, which needs net inflow. Its neighbours all have coefficient zero. To clear its own account X must therefore receive a positive multiple of three payments and issue as many, already at least six edges.

Thus eight payments are necessary and sufficient for the first meeting away from W. At eight the recipient must be on the opposite lane. Nine are necessary and sufficient for a destination of nonzero stock coefficient. These bounds concern the specified meter and release, independently of any particle interpretation.

## 2a · Can both signs travel through the same station?

**No single station on this meter can pass either sign on demand in the next payment.** Fix its cold holding and ready door. In two separate trials require exactly one free task there, the whole signed change there and opposite signs between trials. Allow the station to use different exits. For a transfer in one ordinary payment, the payer must return to zero change and the payee must receive the sign. Assume no other simultaneous payment.

| Stations | Coefficients of the three neighbours | Possible nonzero signs at the station | Of these, how many can the next issue transfer? |
|---:|---|---:|---:|
| 36 | 0, 0, 0 | 2 | 0 |
| 42 | −1, 0, +1 | 1 | 1 |
| 7 | all +1 or all −1 | 2 | 1 |

These are local upper bounds. They allow every ready door even if the global preparation cannot reach it. At the 36 stations the stock and the door both enter the reading. Every outgoing payment transfers zero. At the other 49, receipts change no local sign. Count the negative sum of the coefficients paid out since the cold opening. Each full turn contributes zero. With three different coefficients the two partial sums are either equal or one is zero. With a repeated coefficient \(r\) they are \(-r\) and \(r\), but only \(r\) can leave. Outside these 85 stations the inventory is identically zero.

[The finite check](pair_bounds.py) independently evaluates the calibrated price offsets before and after each issue for all 85 stations, two cold holdings, three initial doors and three current doors. Thus 43 stations can display either sign in this relaxation and **none** can forward both. A nonzero transfer lands at one of the 36, so the very next single payment cannot carry it onward intact. A measurement of transport across a region can instead include residues at several addresses and several payments. That is a different test, still requiring a response independent of the launch apparatus.

## 2b · Why passive observation misses a sign

Compare the split release with two grants at C. Allow arbitrary common exterior residents of zero or one and arbitrary exterior ready doors. Require a single continuing surplus, no later grants or marks and the measured cyclic orders. Outside W and C even pooling all compact payment journals cannot distinguish these preparations. The proof includes later visits through the launch sites.

In the neutral case C first pays W. In the split case the unit is already there. In both, W pays A, gets a return and pays B. The flight reaches C through I, J, K, A, T, D and F. In the split case C now pays W and gets a return. Both are about to pay out of C. The only different ready door is W's, towards A on split and C on neutral.

Write * for the exterior door of each boundary station. Read each triple cyclically starting at its first character.

```text
W   ABC or CAB       A   KWT
C   *FW              F   *DC       D   *TF       T   *AD
K   *JA              J   *IK       I   *BJ       B   *WI
```

Start counting directed contacts afresh just before C pays out. Until C's fourth issue no directed contact can repeat. The first repeated issue from any other station would require four receipts through only three contacts, giving an earlier repeat. Absorption ends the comparison.

Consequently each exterior door can return at most once in this interval. At each of the seven other boundary stations the first issue goes straight out. The station must have one outside arrival and one internal arrival to take its first inward turn. Either can happen first. Further inward turns then follow the internal arrivals. Omitting these excursions, the internal order, if completed, is

```text
C → F → D → T → A → K → J → I → B → W
W → A → W → B → I → J → K → A → T → D → F → C
```

The neutral case inserts W → C → W between the lines. The split case instead appends C → W → C. These two private payments take place before the next exterior exit in each case. All ten stations have then used each door once, with the original difference at W restored. Repeat the argument. An incomplete trip gives the corresponding common visible prefix. As an independent finite check, [the comparison](pair_bounds.py) allows **all 40,320 orders** of first returns through the eight exterior doors. It checks every visible directed payment, every exit and the restart, even for orders which the exterior cannot produce.

## 2a and 2b · One grant reveals the difference

In the first apparatus, a path of twelve exterior stations joins the exits of K and C. Number them 0 to 11 from K. Aim each end towards a vacant reader at 5 or 6. The reader's first payer is its neighbour towards K for the pair and towards C for split and neutral.

The first proposed follow-up failed. On fresh copies after clearance, give B two grants. Look for B naming W, A naming W or F naming C as its first new payer. When B's next neighbour O after I was off the path, 32 of 192 trials gave **both A and F**. On the remaining geometries 2 of 132 gave both. We also tried one grant at each occupied outside address separately. Across 2,160 choices, only 44 distinguished split from neutral in the outside books. Twelve were at D and 32 at F. Of those 44, twenty had zero stock coefficient. On 76 of the 108 settings no single choice worked. A grant to an empty address causes no issue. Two grants at B always separated the full outside books.

Inspection suggested a different reading. On the 16 placements with O off the path, put a resident at O ready to pay B. All first-stage journals remain unchanged. After clearance grant B just one unit. B pays O, O returns it, B pays W. For split the route runs through A and K towards station 5 from 4. For neutral it runs through C, F, 8, F and D. The **first new payer at 5** is therefore 4 or D. Later receipts can give both. The initial middle reader already recognizes the pair. This prediction worked on all 192 changed preparations. With O vacant one grant at B never gave this second reading. The detector was chosen on the earlier records and then tested on the changed apparatus.

For a separate test, turn all eight exterior neighbours back towards the rings. The signal travels through W again. C pays out a second time and the next payment reaches a vacancy X. The two openings take 53 and 52 payments respectively. That count includes private traffic. The outside books still agree.

Now B pays O on a single grant. O pays M and gets a return, pays X and gets a return, then pays B. B pays W. A new path joins the next exits beyond K and F, with both ends aimed at its vacant middle. On the first guide the middle receiver **32676893** records payer **32676882** for split and **32676868** for neutral. Across 21 eligible placements, both priorities and both launches, all **84** first receipts gave the predicted side. With M empty the inquiry ended there in all 84 controls. The original books stayed unchanged. As the passive bound rules out zero, one grant is sharp for this prepared outside comparison.

## Scale and replay

The 311 checked registers, including the calibration support and two rings of neighbours around the apparatus, lie in the same depth-ten tile with prefix 15. The recursive side reader needs no parent crossing there. Keeping the same numerical addresses at levels 10 through 202 preserves each tested oriented contact, receiving order and collector status. The protected homes miss the contacts throughout. With the same unmarked doors, vacancies, residents and grants, induction on the paid steps transfers these records to all those charts. Only Level 202 was run here. This local result neither fixes a physical length per contact nor constrains a mode that needs a larger environment.

Use [the guide selector](pair_guides.py) and [native acquisition](pair_acquire.py) in this directory. Run `python3 -IB pair_acquire.py` with NumPy and a C compiler. It compares all four archives at collars four and seven. Unused exterior stations have no stock. Run `python3 -IBS pair_probe.py` for the [launch](pair_read.py) and [probe](pair_probe.py) checks, then `python3 -IBS pair_bounds.py` for the order and level checks. SHA-256 values refer to the uncompressed records.

| Records | SHA-256 |
|---|---|
| [Launch and prices](pair.json.gz) | `bf5b599485c2762e164d92aec347561fc89ad6a2a681de083b32ba8f4c49e552` |
| [First inquiry](probe.json.gz) | `f7f773233a09c59f7eb720e36ad93b7f2aaddae723aed43b6632a7449b6384be` |
| [Changed apparatus](relay.json.gz) | `4c09cfffef14ccdb08ee69515857a6ec11fb01eae3b669c26f03def276fb6d9b` |
| [Full return](mirror.json.gz) | `3f4aab375bd65bd162623010083ae7c8bdf0df79a57672555b1dce1b7944a015` |
