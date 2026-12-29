# Where a conserved reading stays after emission

**Three sources give the same paid arrival, yet observers around the sources can recover three different conserved values after capture.** The value follows a change in the doors used along the way. Even the source with value zero gives the same intermediate value as the other two at the second handoff. This locates a distinction that a detector of the bare travelling unit would miss. [Plan and sequence of controls](PLAN.md) · [Readings](readings.json) · [Charge classification](CLASSIFICATION.md)

A [return through the source region](return/README.md) gives a sharper test. For each of the three source readings a flight can pay any of three final witnesses. On the same launcher and reading, an earlier payment off the outward route changes the later witness when the very same flight returns there.

With two inputs, [18 of the 85 reporters](loop/README.md) recover the two increments separately after the flights meet. The same joint books permit four matches of incoming excesses to outgoing payments.

On [two successive circuits](circulation/README.md), three local task prices recover the signed flow from the change in relative costs. Two receipt credits distinguish the three donors even when a separate grant restarts the downstream flight. Both probes reach back into the source region.

**[Two disjoint groups](neighbourhood/panels/README.md) can each read the same sign on one run with unknown vacancies.** The 36 signed stations and 49 neighbours use only fresh contacts. Delaying the neighbours’ payments erases a distinction in their books. For settled stocks and hands this sign exhausts the distinctions immune to arbitrary grants beyond 94 working contacts from the crossing, even for nonlinear detectors.

## What the receiver sees

On the prepared complete Level 202 sphere, open a single grant at one of three registers. Keep the other grants, ready doors and stocks fixed. Registers are twice a physical triangle number plus its lane. A credit counts a payment received by the named register. The indices along a route below count transfers and imply no common elapsed time.

| Launch | Weight at launch | First receiver | Second receiver | First credit of 33358363 |
| --- | ---: | ---: | ---: | --- |
| 32670748 | 0 | 32670725 | 32670726 | From 33358346 |
| 32676866 | +1 | 32670725 | 32670726 | From 33358346 |
| 33358336 | −1 | 32670721 | 32670726 | From 33358346 |

Each route takes 13 payments. The last 11 directed payments agree. From 32670723 onward the compact books of the three unmarked flights agree, including the challenge. With one further local grant, 33358363 pays 33358366 on the latter's first credit. The challenge alone leaves the task dark. One known local deposit and the challenge complete the same task. A deliberately added source bit reaches the task and changes the book. Thus the instrument can read a carried distinction. [52 exposures](books.json.gz)

The same equality holds for an arbitrary downstream detector given the same opening, boundary inputs, service phases and subsequent operations. Here no source labels, pair pages or distinguished clock reports enter the unmarked common lead. Induct on local services. The same hand, stock and inputs cause the same issues and ordered receipts, preserving every downstream record. Returning to previously used stations can break this agreement. A [separate optical test](../photon/crossover/README.md) measures just such a return.

## Why the source reading survives

Assign a weight $q_u$ to each stock unit at register $u$, zero at a collector. If $h$ is its next door, give the hand a reading $b_u(h)$ with $b_u(0)=0$. When that door pays $v$, require

$$b_u(h+1)-b_u(h)=q_u-q_v.$$

This cancels the stock change $q_v-q_u$ on each payment. The hand cycles through three doors, so this prescription works exactly when $3q_u=\sum_{u\to v}q_v$. Over the reals with one common collector, every such weight is equal to the collector weight. [Native reduction and proof](CLASSIFICATION.md) · [Lean maximum principle](Charge.lean)

Now count modulo three, writing $2$ as $-1$. On the specified 36 registers the working-neighbour equations have one free coefficient. Choose the orientation by calling 32676866 positive. Eighteen registers have each sign. All others have zero weight. The first paid doors of these 36 registers and 49 working neighbours suffice to read all the hand terms. Imposing even one of the three omitted equations at collectors 32677315, 33358365 and 33360935 removes the solution on this support. The [independent reader](read.py) obtains the weights by elimination from the contact lists, without the coordinate construction.

Every reporting register starts with one unit. None can spend its last unit, so after each clearance it again has exactly one. The weighted closing stocks therefore agree. After the task and any disturbances, grant one unit to each of the 85 stations. Its first new issue identifies its previous ready door, even if it received more payments in the meantime. Sum the 85 hand readings and subtract the same measurement on a matching blank. The result equals the sum of all extra grants weighted at admission, modulo three. The argument applies after any further finite service that clears, with common external inputs in the two arms. A common grant need not take the same route in them. The comparison uses local reports assembled by the reader. No message delivering all 85 reports to one observer is assumed.

For a single excess followed through $x_0,\ldots,x_k$, the change in the sum of hand readings is exactly

$$\sum_{j<k}(q_{x_j}-q_{x_{j+1}})=q_{x_0}-q_{x_k}.$$

The moving excess has weight **0 after one transfer, −1 after two, then 0 through capture** in all three arms. All launch differences are already present in the hand records after one transfer. This rules out identifying the conserved reading with a charge carried by the bare unit. It leaves a collective response involving the surrounding records open. At the later 33358346–33358363 crossing, [an exhaustive local calculation](neighbourhood/README.md) excludes all grounded three-valued stock weights with support within 45 contacts as a nonzero charge on that bond.

## Why three values do not count families

In the local triangular chart of a depth-ten tile, take down triangles with lower corners $(217+i,511+j)$ and give them the coefficients of $X^iY^j$ in $(1+X+Y)^8$ modulo three. The adjacent sums are the coefficients of $(1+X+Y)^9=1+X^9+Y^9$. In tile 15 the three exceptions fall at the physical collectors. [Geometry and verification](ternary.py) checks the actual native neighbours and the disjoint opposite lane.

There are $20\cdot4^{192}$ such tiles. The contact pattern lies inside the tile, and advancing the tile number by 257 preserves the collector test. Discard at most seven tiles containing protected homes. On each of at least $\lfloor20\cdot4^{192}/257\rfloor-7$ remaining copies, either lane gives an independent weight pattern. A grant at one support hits only its own coordinate. This is a lower bound by translation. The acquisition uses only tile 15 with lane 0 on the support. Many independent three-valued records can coexist on this geometry. Their existence supplies neither three charged masses nor an electric unit.

## Does this three-way measurement single out Level 202?

**The entire apparatus fits on every complete sphere of level at least 10.** This is a statement about the existence of a corresponding preparation. It gives no frequency of occurrence on a standard opening.

The [chart audit](depth.py) covers all 508 archived settings, counting the repeated controls. It finds 204 active registers. Their 612 ordered doors, all parked sites, every grant location and every contacted neighbour fit on 248 registers in the same depth-ten tile. The local chart and collector decisions agree at the original addresses at Levels 10–14, 201–203 and 210. The complete-sphere placements use the declared five face and fraction draws. The bounded patch at 202 has a different boundary and placement. [Correspondence and controls](depth.json)

For every level \(L\geq14\), the number of tiles is \(20\cdot4^{L-10}\). At least 19 have the same residue as tile 15 and at most seven can contain a protected home. Choose one of the remaining tiles. A contact internal to the depth-ten subdivision uses only that subdivision's ordered triangle addresses. Translating by a multiple of 257 tiles preserves every relevant collector test, and translating the supplied preparation preserves lane, door and local priority order. Start with the corresponding stocks, hands, grants and marks and leave the exterior quiet. Induct on ordinary half-services. Each recorded debit uses a matched door, each working receipt a matched priority slot and each grant a matched address. No payment activates the exterior. The same books therefore follow, with corresponding register names. The explicit chart checks at 10–13 supply the smaller cases.

For a held control on Level 14, 32676932 pays door 0 and 33360932 pays door 1. Both payments reach collectors. Translate by a single tile instead, retaining the ready doors. The two recipients 34774467 and 35458087 each record a first credit, with compact words 3 and 5 respectively. The native acquisitions at 14 cover this control. The 508 settings transfer by the contact argument. Run `python3 -B depth.py` to check both.

The three values arise from the closure of each three-door turn modulo three and the three special collector contacts in this preparation. A mass spectrum specific to Level 202 needs a further observation that breaks this correspondence.

## Which readings transfer?

The two priority orders and a common disturbance of zero or six further grants give four settings per preparation. Opposite grants cancel whether simultaneous or serial in either order. A doubled positive reads negative, a doubled negative reads positive and three equal grants read zero. A single positive and two negatives with a neutral grant read negative. On advancing each uncommitted support hand one door, all three original single flights and tasks remain identical to their earlier records. The shared comparison still works. A lookup selected afterwards among 143 initially quiet stations first distinguished the original singles at credit 19 of 32674309. All twelve new prefixes were absent from that lookup. The undisturbed original minus and double minus already gave that station identical compact probe books under both priorities. [Changed hands](held.json.gz)

This is a different test from the [Level 0 signed clock gates](../../collective_current/signed_source/calibration/dose_ladder/README.md). There the reading concerns the response of a terminal ticket to moving a background grant. Here it concerns a modular sum around the launch.

For the changed opening, try one through twelve units at each donor. The same meter predicts every one of the 144 funded readings. Each marginal step is the donor's signed weight, with wraparound modulo three. No individual station's complete incoming side sequence, including its length, separates the readings across these trials. Adding the outgoing payments and priority gives four exact retrospective lookups among 191 stations. [Calibration records](doses.json.gz)

Keep their tables fixed and use each new compact probe book with its reception priority as the key. No table receives funding information, an earlier clock or the disturbance setting. An absent key earns no prediction.

| Local station | Doses 13–16 on the same opening, 48 trials | Doses 1–12 after another hand change, 144 trials |
| --- | --- | --- |
| 32674317 | Two incorrect, 46 unseen | All unseen |
| 32676864, 32676868, 32676871 | All unseen at each | All unseen at each |
| Shared first-door rule | 48 correct | 144 correct |

Rebuilding the tables after inspection leaves one station, 32676871, with a lookup on all 336 funded trials. It is adjacent to 32676866. The following independent control tests that observer directly. [Higher load](more.json.gz) · [Changed opening](shifted.json.gz)

## The same flight with three different surrounding readings

Before firing 32670748, make exactly one payment into each of two physical collectors. Supply a fixed opening in which all four possible payers already face their collector. Each extra grant goes directly into its collector. The two independent choices are which neighbour pays.

| Collector | Weight-zero payer | Weight-one payer |
| --- | ---: | ---: |
| 32677315 | 32677318 | 32676932 |
| 33360935 | 33360928 | 33360932 |

In all four settings every scientific issue, receipt and subsequent task agrees, including the launch itself. Both collector counts and the total funding agree. Against a matching blank with no outlet payments, the meter gives **0, +1, +1, −1** in binary order of the two choices. The same readings occur with the science source off. A separate mark on the scientific source reaches the task. This changes the received word while keeping the conserved reading fixed. These two interventions separate the transmitted information from the conserved source reading. [60 exposures and controls](bystanders.json.gz)

Exactly two observers suffice on the four unmarked settings under either priority. Each positive payer reports whether its first new issue still faces the collector or has advanced one door. Sum the two advances. One station cannot do this from its own fresh compact probe book. Of 165 active stations, 137 give one book each, including 32676871, and 28 give two books each at fixed priority. Three answers would require at least three books. This minimum concerns those probes and that menu. The full meter covers a much larger class of disturbances. [Independent counts and witnesses](readings.json)

## A real charge inferred from fresh payments

Three grants at either signed source give exactly the same future unmarked payments as one at each of its three zero-weight neighbours. All three neighbours retain an extra earlier credit in the first arm. Each can recover its entire local funding from the first new issue with absolute dates. Even an arbitrary joint reading of new payment routes alone has a finite capacity for distinguishing constant real increments as the load grows. [At three grants and at the general bound](TURN.md) · [43,180 clock readings](TURN.md#what-an-observer-can-recover-from-the-dates) · [Lean counting argument](Charge.lean)

## Replay

Use `python3 -I -S -B read.py` to verify the archived readings with the standard library. Use `python3 -B ternary.py` for both physical tiles and `python3 -B acquire.py` to repeat the native trials. The opening parks the guide and reporting stations and leaves other working stations empty. Every working payment is matched at both ends. Only physical collectors can receive an unmatched issue. Collars of seven and ten contacts give identical books. The reader scores the fresh probes separately from the later inspection of funding, paths and stock balance. These results concern a prepared apparatus on the reference law. Its charge orientation, selected support, initial hands and task are supplied.
