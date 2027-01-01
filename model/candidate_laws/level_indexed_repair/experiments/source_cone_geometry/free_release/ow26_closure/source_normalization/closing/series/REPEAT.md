# Can the same three grants be priced repeatedly?

**2a and 2b · bounded Level 202 · OW-26.** Each substitution lets the exterior buyers save three grants while matching every next job and payee at clearance. Observer 2 can still tell how many substitutions were made. After four purchases it has received **377 plus three per substitution**, independently of their order. Pricing its accumulated history can change the energy conclusion.

[First comparison](../README.md) · [Orders](../turns.json) · [Paired books and control counts](repeat.json.gz) · [Reader and acquisition](repeat.py)

## A return on observer 2's own records

Start from the primed, infilled blank of the [original purchase](../README.md). The three neighbours of 2 are empty. Use the two exterior orders called `same`.

* **F** admits a triple at 2, clears, then admits the 197 together and clears.
* **G** admits the 200 together and clears.

The original formation paid before the common silent infill. Here the first F pays after infill. Its three tickets and both first exterior orders reproduce the original [width-14 books](../books.json.gz) exactly. Applying the same donor price before and after infill assumes that these local conditions suffice.

Between purchases check that 2 has its original next door and both its issue and receipt counts divisible by three. If needed, fund 16 one unit at a time. Let each grant clear unless 2 has just issued through its third door. At that event stop immediately. Proceed with the next purchase at the resulting cut.

| Purchase | Grants at 16 before it | Receipts / issues at 2 before it on all G | At clearance on all G | At clearance on all F |
|---|---:|---:|---:|---:|
| 1 | 0 | 0 / 0 | 34 / 34 | 37 / 40 |
| 2 | 8 | 36 / 36 | 131 / 131 | 137 / 143 |
| 3 | 2 | 132 / 132 | 246 / 246 | 255 / 264 |
| 4 | 0 | 246 / 246 | 377 / 377 | 389 / 401 |

At each entry to F or G, 2 has one unit and needs one more to authorize its next job. At the second and third entries the last steering transfer is still propagating. Another receipt could supply that unit. This is an instantaneous local shortfall, distinct from a purchase price measured at clearance. On every F, 2's first three new entries are issues through doors 0, 1 and 2. Its complete earlier words and absolute clock readings have changed.

All 30 nonempty prefixes through depth four run on widths 24 and 28 in both traversals, with no collector payments. The same-stage steering books agree across prefixes. The following signed increments depend only on stage and current letter. Thus eight distinct pairs of books suffice for all purchases. The reader matches the tickets and reconstructs holdings, door positions and counts on the 858 participating registers from the supplied opening. On width 18 all 16 fourth purchases reach **14 cumulative collector payments**. The archive retains the control counts, including the independent difference of all issues and all working receipts. The narrow collar cannot stand in for the lossless comparison.

## Why the substitution repeats

Use a finite absorbing apparatus with cyclic doors, legal payments, termination, and the first F and G match on the common blank. Retain working holdings and next doors, and count payments to collectors. These data determine the next authorized jobs. They do not specify histories or durations.

Fix any additional grant totals. Move those grants and the F or G budget to the start for purposes of counting. Every issue in the original staging remains legal with future grants already available. For fixed totals, a legal sequence cannot first exceed a cleared comparison's issue count at a payer. At that moment this payer has sent just as many and has received at most as many, so it lacks a second unit. Apply this in both directions to get unique counts, as in [least action](../../../retained_source/shell_balance/Balance.lean). Collector tickets are absorbed and never fund a payment.

Now stage F or G first, then the common additional totals. Their matched jobs give identical additional issue counts and deliveries. Hence **the entire per-payer count difference is independent of the added budget**. This reasoning also covers any common legally reached cut inside a steering pulse. Include its grants in the added budget and subtract its common paid prefix. The two continuations need only clear at the end.

For each payer the first F minus G issue difference is three times the [turn vector](../turns.json) plus three extra issues at 2. At 2 this gives six, hence three extra receipts by local balance. On equal next jobs a single steering unit follows the same path on both sides because only its last recipient can next pay. The difference of six issues preserves the stopping rule. Replacing letters successively proves the count formula and matching jobs at every depth.

A return exists at every finite depth on this fixed absorbing apparatus. Otherwise arbitrarily many single grants at 16 would clear without the return. Bounded cleared holdings force infinitely many issues at 16. Cycling sends infinitely many along the checked path 16 → 23 → 18 → 29 → 4 → 7 → 2. The same reasoning at successive recipients forces 2 to issue infinitely often. During a single pulse each issue leaves one unit there. Each third issue restores the door and both phases since earlier direct grants at 2 come in triples. This contradicts a missed return. At large depth collector losses can occur. The argument requires matching them across arms.

## What would force an energy price?

Suppose every exterior grant adds the same energy E, including the steering grants. Suppose the donor triple always adds D on the local return just specified, including live returns. Require energy balance with matched collector contributions and include every other store or apparatus exchange in the residual difference. After n purchases the all-F minus all-G difference is

$$n(D-3E).$$

If the possible residual difference at matched jobs and collector counts grows sublinearly in n, division by n forces **D = 3E**. A bound B after four purchases alone gives only $|D-3E|\le B/4$. Constant pricing and control of the residual are independent physical premises.

For example, let $H_2$ be the current holding at 2 plus its lifetime issues minus its lifetime receipts. It starts at one, changes only by local grants and increases by three per F. An extra energy $\alpha H_2$ respects every ordinary payment and shifts D by $3\alpha$ at a linear memory cost. The bounded alternative $\alpha((H_2-1)\bmod 2)$ shifts successive triples by alternating signs, violating recurrence of the same D. Finite records at every finite cut do not impose a uniform bound on history prices. Neither the phase return nor the matched jobs establish a common elapsed time, an energy unit or the gravitational response.

Run `python3 -IBS repeat.py` here for the independent checks and `python3 -IB repeat.py --acquire` in the reference environment for the native trials.
