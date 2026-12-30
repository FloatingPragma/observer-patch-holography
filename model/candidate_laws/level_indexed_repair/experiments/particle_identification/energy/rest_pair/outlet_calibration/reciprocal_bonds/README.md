# Two signed currents recover the loads on two weighed catches

A and B are the separate resting captures in the [511 keV work comparison](../../README.md). Four other observers monitored two interior bonds. Their signed readings, calibrated by four independent purchases, recovered every way to share five grants between A and B. They also recovered the original single catches. One added preparation supplied fifteen grants and left **every interior net current unchanged**. Any one of the twelve exterior receivers could resolve the ambiguity by adding its own count.

## What the observers did

On the same bounded Level 202 opening, orient P from 32674307 to 32674310 and Q from 32676868 to 32676893. Neither bond meets either catch. Each end records its own payments and receipts. A net crossing counts +1 in the forward direction and −1 in reverse. Fund the two ends of a bond on separate copies with 4,032 grants each. Every working door returns to its opening setting. At each worker subtract its complete-turn count for the second drive from that for the first, then divide by 4,032. This measures a profile h for that oriented bond without funding A or B. The four end drives include new purchases at both ends of P. Exchanging the drives flips the profile’s sign. The pickup, funding and outlet gates are supplied instruments. [Public forecast](PLAN.md) · [Signed calibration and held books](books.json.gz)

During a single redemption a door can stop partway through its turn. The thirteen workers survey their opening and closing ready doors using paid questions on spare copies. For each payment from u to v its correction is h(u) − h(v) minus its signed crossing of the monitored bond. The three possible corrections at any worker sum to zero. Indeed, three times h(u) minus the sum of its three neighbours’ values equals +1 at the first drive end, −1 at the second and zero elsewhere. This follows from counting full turns in the two purchases and the reciprocal adjacency of the surveyed contacts. Every exterior value is zero. Each door’s net correction is therefore determined by its two surveyed positions. Add the changes at all doors to the net bond count. Summing the local identity over actual payments cancels interior transfers and leaves the response of the admitted source.

| Input on the original catch | Raw net crossings P, Q | Corrected P × 4,032 | Corrected Q × 4,032 |
| --- | --- | ---: | ---: |
| Blank | 0, 0 | 0 | 0 |
| A | +1, −1 | 84 | −324 |
| B | +1, 0 | 70 | 30 |
| A and B | +1, 0 | 154 | −294 |

For loads a and b at the two named catches the calibrated columns are (84, −324) and (70, 30). Their determinant is 25,200. Both strengths are determined, even if real-valued strengths are allowed in the inference. On the six new five-grant splits, P gave 350, 364, 378, 392, 406 and 420 in increasing order of a. Q gave 150, −204, −558, −912, −1,266 and −1,620. Local refills reproduced the genuine travelling arrivals. The raw counts alone cannot distinguish B from AB in the table.

## Which extra information recovers an unrestricted source?

With each worker restored to one resident, let k(u) count its complete turns since the opening survey. The two door surveys determine whether each directed contact received an extra payment during the final partial turn. Subtracting those extras from the net on an interior bond gives k(u) − k(v). On the connected interior all turn counts are thus known up to one common integer. Raising that integer by one increases the inferred funding at each worker by its number of exterior doors. This is the entire ambiguity given the interior net currents and surveys. Gross and ordered interior records can contain more information.

The control realizes that ambiguity on the warmed opening. It adds one grant per exterior incidence, fifteen in total, including two at A and two at B. Compared to blank and to each of the six splits, it produces one extra payment on every working door. The final doors and every interior net transfer coincide with those on the corresponding unshifted run. Putting all fifteen at B gives a different response. Observer 32674332 has one working neighbour and receives exactly one additional payment in each ambiguous comparison.

Each exterior observer knows how many of its neighbours belong to the pickup. Raising the common turn count by one raises its total by exactly that many payments. Its one reading fixes the common integer. Local balances then determine the whole source vector. Applying this inverse separately with **each of the twelve observers** recovers the original blank, A, B and AB, their direct replacements and all fifteen new loadings. The withheld funding records check the result afterwards. [Independent reader](read.py) · [Native acquisition](acquire.py)

[Blind source tests](single_source/README.md) extend the calibration to a single load of unknown strength at any working home. Two exterior readers recognize either original catch against any nonnegative redistribution. [Joint-drive tests](susceptibility/README.md) measured the same cross-response, 420 per 4,032 grants, in both directions. [Replay these comparisons](replay.json).

## Physical scope

The measured quantity is spendable work on a finite reciprocal static instrument. Relating its source strength to an independent electric force or phase on an isolated product remains open for OW-01 and OW-12.

Run `python3 -IBS read.py` for the cold reconstruction and `python3 -IB acquire.py` with the native dependencies to regenerate the archive. Both intake priorities and service enumerations reproduce at collars of widths three and five. The original single-capture receipts are reused from the [outlet pickup](../README.md).
