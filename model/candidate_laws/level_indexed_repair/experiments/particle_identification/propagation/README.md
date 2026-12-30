# A receiver can detect a travelling shortage before the first message about it

On the [stock-four opening](paid_returns/README.md), six receivers
read a three-way source choice by counting replies. A change at one
station sends the shortage along a detour. The last four receivers
keep identical payment records through that test. One spare unit on
the bypass stops the signal.

On five prepared paths on the complete Level 202 geometry, a receiver identifies a source decision on a positive payment from a known neighbor. If the source lets one payment go missing, the receiver learns that decision **two of its own receipt ticks before any marked payment from the source can reach it**. At two contacts the receiver can send an independently chosen answer back. In a separate two-route exposure a junction identifies both the incoming route and a source mark. Beyond their common exit the first receipt distinguishes a shortage from full flow, but every route and mark gives the same first reading in the shortage arm. [Five-path plan](PLAN.md) · [Two-route plan](APERTURE_PLAN.md) · [Scored observer records](readings.json)

On the [standard opening with seeded initial hands](ordinary_front/README.md), a mark from 158 reached all 234 nearby receivers at the earliest contact depth. Each receiver counted payments from a fixed outward neighbour to date the arrival. The same pilot forecast misses at two receivers in the eleventh shell.

## Five positive readings

The register numbers below equal twice the physical triangle number plus the lane (0 or 1). The source A is 2035, physical (1017,1). Prepare four units on each even working register and one on each odd register in the tested neighborhood. One upstream payer initially has three. Its first service pays two other sides. A still receives two real payments, has issued none, and can choose independently at that cut whether to accept one laboratory reserve unit and whether to mark subsequent payments. With the reserve it next pays all three sides. Without it the third side goes unpaid. The readout compares arms with the same opening hands. Each of the five distances uses a separately prepared path on the same physical geometry. After release, intermediate stations use ordinary service.

Each receiver reads a different *actual payer* depending on A’s choice. At every depth the marker can ride the first distinguishing payment in the filled arm. In the shortage arm the source mark arrives later. Two ticks in this table are two positive receipts at the indicated receiver.

| Contact distance | Receiver | First differing book entry | Receiver credit | Payer with shortage / filled | First marked credit with shortage / filled |
| ---: | ---: | ---: | ---: | --- | --- |
| 1 | 2038 | 5 | 2 | 2037 / 2035 | 4 / 2 |
| 2 | 2037 | 8 | 5 | 2042 / 2038 | 7 / 5 |
| 3 | 1938 | 11 | 5 | 1949 / 1943 | 7 / 5 |
| 4 | 2011 | 13 | 7 | 2004 / 1994 | 9 / 7 |
| 5 | 1592 | 17 | 8 | 1599 / 1581 | 10 / 8 |

**Why these are earliest readings.** The native issuing lane can influence only its direct neighbors in one committed service. Induction bounds the distance reached after d such services by d, with all initial data outside the switch matched. Each receiver has a unique shortest path of the stated length. The notebook already distinguishes the switch after that many services. That proves earliest possible contact depth on these preparations. The service count is used only in this locality proof.

For a fresh symbol riding fixed traffic, causal edges instead join successive entries in an observer's book and each issue to its matched receipt. No later local output can depend on the new symbol without such a chain. Copying one persistent bit on every issue propagates along every available chain. Here both the actual flood bit and an independent reconstruction of ticket reach give the first marked entries in the table. The scorer checks both ends of every internal ticket. It checks that removing either marker preserves the unmarked contacts. The contact bound concerns ordinary local service with its stated schedule, and the payload bound concerns fixed paid traffic. To infer a metric speed, observers would also need calibrated ranges and clocks in the same reconstruction. [Native service](../../../service.c#L76) · [Fixed-traffic detector at 71](../../four_body_field/contact_deadline/README.md)

## An independently chosen answer on the same flight

In the two-contact case B = 2037, physical (1018,1), opens its reply shutter on a positive intake from 2042. B reads it at credit 5 when A launched the shortage and credit 6 when A filled it. The corresponding payer and ticket ordinal agree in the two preparations. B can admit its own one-unit reserve and independently set a second fresh mark. A's first decision was at credit 2. When the shortage reached B, leaving it unfilled gives A a payment from 2044 at its credit 7. Filling it gives A a payment from 2038 at the same credit. A has recovered B’s independent decision after five of **A’s** own receipts. With both marks disabled the two payers still give the full answer. In the unfilled return arm B’s first paid mark reaches A at credit 9. In the filled return arm it already arrives at credit 7. If A filled the outbound gap, B’s further reserve gives the same full A book over the entire measured interval. [32 source and reply settings](books.json.gz)

## Two incoming routes and one exit

Keep a single shortage and equal initial funding on two interchangeable routes out of A. Changing A’s first ready side exchanges which of two outgoing contacts misses one payment. B = 1930, physical (965,0), is the meeting point. D = 1935, physical (967,1), is the receiver beyond it. There are exactly two shortest paths from A to D.

- 2035 → 2044 → 2021 → 1930 → 1935.
- 2035 → 1940 → 1947 → 1930 → 1935.

At credit 5 B receives from either 1947 or 2021 on the *paid* route. That ticket also reports the independent source bit. The four combinations of payer and mark are distinguishable there. B sends two payments and omits D on either shortage. In all 16 shortage settings, D’s first fourteen book entries agree. At its credit 8 (entry 14), D receives from 1932. When the source fills the gap, D instead receives from B at this same credit. The leading reading therefore identifies the moving shortage and gives the same answer for its two incoming routes.

**Why a second independently chosen source symbol has no channel through this absent contact at the leading decision.** At distance four an influence must use a shortest physical path. Both end at B→D. Conditional on that contact being absent on both arms, no new payload is delivered on it. The other two potential payers at D both lie five contacts from the source. With matched initial conditions away from A, matched timing and priority rules, and no separately coupled signal, D's local history through the leading decision agrees. A’s initial choice of side is confined to A, which has no prior issue. This implication is specific to this single missing common output.

The distinction reappears later. When A’s independent marker is on, D can already distinguish the two routes on its **ninth** receipt from 1928. With the marker off, D’s entire measured book agrees for both routes while B's analyzer is held off. B can choose to put its own bit on its later payments according to its fifth payer. D then reads the analyzer at credit 10 from B. Fixed-off, fixed-on and reversed analyzer arms verify its interpretation. In the filled intake B's decision uses its fifth payer and the bit is installed after its sixth receipt, before its next issue. The measurements distinguish an incoming directional signal, an arrival common to both routes, and later delivery of a route record. Independent polarization of a neutral free quantum remains open. [32 aperture settings](aperture-books.json.gz)

## Domain and reproduction

The preparation is a specified local neighborhood on a complete Level 202 opening. The service reads only adjacent registers from the preceding half-service. The physical sides and collector-free neighborhood are computed from the full subdivision. The measured histories sit a sufficient number of contacts inside the truncated computation that exterior data cannot affect them during the recorded prefix. The two collars of radii 16 and 17 give identical saved records. In the five-path acquisition the sum of saved radius and maximum work depth is 15. In the aperture it is also 15. This justifies the complete-sphere inference without executing its remote homes. The preparation supplies the initial routing, stock pattern, switchable reserves and label writers. Persistence for arbitrary later times, free-particle energy and electric neutrality are separate questions.

Run `python3 -B run.py` and `python3 -B aperture.py` to regenerate and compare every notebook. Run `python3 -I -S -B read.py` to recompute all readings from the archived words and physical neighbor rosters independently of the engine.

Three follow-ups use independent controls. A trap consumes one deposited unit per absorbed shortage, two marks act in either order on one free flight, and two spatial switches perform distinct reversible permutations on the three arrival positions of a single surplus. [Absorption](trap/README.md) · [Mark operations](marker_gates/README.md) · [Reversible routing](../photon/routing/README.md)
