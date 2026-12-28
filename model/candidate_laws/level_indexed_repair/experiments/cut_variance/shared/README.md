# One extra message changes the entropy of a shared boundary record

Observer 188 receives a payment on its own credit **1874**. It can tell whether the payer was 151 or 235. An ordinary outgoing payment carries its answer to observer 235, which reads it on its own credit **1862**. The two credits belong to different clocks. Providing this one answer lets the outer observers distinguish two preparations that their original instrument grouped together. The stations pay through exactly the same doors at the same local entries throughout each paired experiment.

For gravity this is a test of **which entropy belongs in the fixed-volume balance**. Even after specifying the source preparations and requiring observers on both sides to agree, the available shared entropy changes with the records they retain. The experiment measures how much, including a case in which the sign changes. [Registered comparisons](PLAN.md) · [Forty-eight reporter runs](relay.json)

## What both sides can read

We used the four-source experiment on complete Levels 0 and 3 and a bounded Level 202 patch. Four switches either move four existing grants between paired sites or turn grants on and off. At each of the 72 boundary and preparation combinations, one cohort pools the local ordered payment words at the inside endpoints and another does the same at the outside endpoints. “At clearance” is a laboratory stop. Each credit appearing in the books belongs to the observer who received that payment. A working door can be read from either endpoint.

On this finite menu, two settings with identical inside words must give the same inside answer. The same holds outside. Connecting all pairs that look alike on either side, including chains of such pairs, gives the finest classification readable independently by both sides. Any shared answer must be constant on each connected class. Conversely, each endpoint cohort can look up the class using just its own books once calibrated on the menu. This is the finite *common part* of the two observations. It specifies what is knowable with the enrolled compact records and apparatus. Including additional message fields or other preparations can change it. [Raw inputs and signed-current baseline](../README.md) · [All 72 classifications](readings.json) · [Common-part definition](https://docs.dit.io/en/stable/measures/common_informations/gk_common_information.html)

On the bounded Level 202 opening with seed 1500, the region eight working hops from 0 contains all four deposits in every location setting. Its signed outward count is always four. The inside and outside cohorts agree on **four** distinct classes of source settings. At seven hops they agree on **five**. In both cases they can learn about the interior even with identical net funding. These particular two partitions are nested. Other adjacent shells in the experiment yield incomparable partitions.

One of the distinctions has a simple physical reading. On door 192–239 the observers exchange the same four identified tickets. In setting 5, ticket (192, side 2, ordinal 604) comes before (239, side 0, ordinal 595). In the other fifteen settings the two tickets come in the opposite order. Reversing the processing order for incoming contacts preserved all sixteen forecasts in a new native run. The credit at 239 for the first receipt from 192 in setting 5 shifted from 1782 to 1781. On the second opening, seed 1499, the eight-hop cohorts distinguish eight classes, but none of their probabilities changes in the correlation test below. [Held priority control and dates](turnaround.json)

## What the extra payment tells observer 235

The enlarged eight-hop instrument keeps its old four-way reading and adds the yes/no field on the original paid ticket from 188, side 0, ordinal 627. Home 188 sends it at credit 1876 and home 235 receives it at credit 1862. The reporter marks yes in settings 1 and 5, after receiving from 151, and no after receiving from 235. The mark widens the survey without supplying another unit of funding. We reserved two of the five opening labels for affirmative and negative replies and installed the reporter. Neither the source grant addresses nor the setting number is passed to it.

| Record available at the eight-hop boundary, seed 1500 | Shared classes at clearance | Entropy slope at uniform exposure |
|---|---:|---:|
| Complete compact books with reporter disabled | 4 | +ln(3)/16 |
| Old four-way reading plus the single yes/no field actually delivered to 235 | 5 | 0 |
| Complete compact books with reporter enabled | 6 | −ln(7)/16 |

The single reply splits the old class {0,1,4} into {0,4} and {1}. This recovers the exact five-class seven-hop reading. Inspecting *all* the new compact words reveals one further distinction, separating setting 11 from seven alternatives with the same answer to the yes/no question. The extra distinction was found while reviewing the tagged books. It also has a two-ended reading. Within that eight-setting class observer 26 issues ticket (26, side 0, ordinal 630) to 45 in all eight cases. Only setting 11 carries the reply bit on that ticket. It leaves on 26’s credit 1886 and arrives on 45’s credit 1909 in that case. The original four-class reading plus these two ticket queries recovers the complete six-class result. Reversing the meanings of the two label bits preserves both class partitions. Disabling the reporter restores the four-class baseline. Across all 48 clearings, erasing the two reserved bits reproduces the original local contact words and all remaining payload bits at every participating station. [Native reporter and controls](relay.py) · [Boundary books](relay-books.json.gz)

## A fresh probe on the same source

After the clearing, we supplied a single new unit at 45 in settings 2 and 11. From its opening hand and original compact payments we predicted its next issue. In all six new probes, home 45 sent ticket (45, side 0, ordinal **639**) on its credit **1911** and home 66 received it on its credit **1946**. Setting 11 carried the new field in the truthful and inverted arms. Setting 2 and the disabled controls carried neither reporter bit. Thus a third observer could read the change in message content while measuring exactly the same direction and dates. [Fresh probe measurements](relay.json) · [Independent receipt audit](relay_check.py)

This distinction extends to a specific class of future instruments. Start with identical stocks, hands, contact lists, service settings and mechanical histories. Issuance depends only on excess stock and the next cyclic door. Receipt adds one unit and one credit. The payload affects the record merge and stamps. At a common service visit the same homes therefore send and receive through the same doors, preserving the mechanical data needed for the next visit. Induction also covers any finite controller choosing later admissions or visits from these projected histories, with a common random tape if needed, within the service's execution limits. An instrument that reacts to which message was received may choose a different next action. The implication applies to label-only changes at fixed mechanical opening and matched interventions; it does not equate these routed currents with free motion in a metric. [Native service](../../../service.c) · [Adaptive induction](../../source_clock_gravity/AdaptiveSurvey.lean)

## What would a physical area have to do?

Let m index the 16 preparations in binary and give it weight (1 + t sₘ)/16, with sₘ = +1 for an even number of switches and −1 for an odd number. All one-, two- and three-switch distributions stay fixed. These are laboratory exposure weights, and t is a preparation parameter. For a class of size n whose even count minus odd count is d, its probability is (n + t d)/16. Differentiating Shannon entropy in nats at zero gives −Σ d ln(n)/16 over the observed classes. The binary question on 192–239 alone has slope ln(15)/16. The full shared record uses the classes in the table instead.

For any independent per-preparation area measurement Aₘ with affine ensemble mean, define C = Σ sₘ Aₘ. If the chosen entropy is physical, the path preserves proper volume, and the uniform reference saturates the entropy–area ceiling, first-order balance requires ηC to equal **−ln(3), zero, or +ln(7)** respectively. The predictions use the same exposure convention and no fitted absolute area offset. A ruler based only on unchanged routing assigns the same area to paired reporter-on/off runs. If the other physical hypotheses held on both and both residuals had magnitude at most ε, that ruler would need **ε ≥ ln(21)/32** nats per unit t for the complete compact records. Each residual is an entropy derivative plus the area derivative multiplied by η. The bound follows by subtracting the two residuals. [Finite derivative and residual proof](SharedContrast.lean)

The source experiment therefore fixes falsifiable area contrasts for identified record choices. Actual proper area, proper-volume matching, physical entropy selection and its normalization against independently weighed matter remain open. The reporter is a different physical preparation with different labels. A law coupling gravity to its changed records could predict an area change as well. An independent survey on the same arms would distinguish that prediction from the unchanged-route account. [Regional area test](../../transverse_survey/README.md) · [Gravity criteria](../../../openwave/GRAVITY.md)

## Replay

From this directory:

~~~sh
python3 -I -S -B measure.py
python3 -I -S -B relay_check.py
python3 -I -B turnaround.py
python3 -I -B relay.py
~~~

The first two commands decode the archives. The final two reacquire the held priority change and the truthful, inverted and disabled reporter runs from v0.1. [Source menu](../PLAN.md)

From the repository’s `Lean/` directory run `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/cut_variance/shared/SharedContrast.lean`.
