# Can receipt credits and prompt ticks both run uniformly?

**2b · Complete Level 4, opening 962053, level-indexed repair v0.1.**
No. On **each of the nine books** the first quarter earns over four
times as many receipts per prompt round as the last quarter. We can
bound this even across breaks in the sequences of immediate replies.
The measurement uses the two orderings of the same preparation.
The final law remains open.

## Counting through a silence

An event here is a reader's intake close. Match a payment between
two of the nine readers by contact and ordinal. Omit issues with
no earlier intake. Draw a step of weight one from the last intake
before issue to the receiving intake, and a reverse step of weight
minus one. A reverse step subtracts a count in a calculation.
No information travels backwards.

By the [service argument](README.md#why-the-rule-works), a payment
between these events advances one opportunity. All nine readers start
with stock four, each incoming payment leaves enough to pay and no
issue block exceeds three. These conditions matter. Two such steps
make one prompt round. They count offsets in the alternating service
that can be recovered by comparing books. They give no duration in
seconds. We never read a scheduler timestamp.

On each connected piece choose an arbitrary origin. Propagate signed
lengths along the steps. Check every other step against those lengths.
At 146 the ends of **631 of 860** consecutive gaps belong to the same
piece. Of those gaps 531 take one round, 83 take two and 17 take three.

Add a forward inequality of at least two steps from each intake to
the next at the same reader. If their signed lengths are $p,q$ from
their respective origins, the second origin must exceed or equal the
first plus $2+p-q$. Each chain of these inequalities gives a lower
bound by addition. The [integer check](drift.py) propagates the
strongest available bound to each piece until no bound improves.
A finite bound suffices even where there is no upper bound.

## Compare equal numbers of local gaps

With $n$ intakes take the first and last $\lfloor(n-1)/4\rfloor$
gaps. This choice followed inspection of the books. Use every gap
in those windows, including the ones with no prompt witness. The
early endpoints in each row are in one piece. The late column is
a **lower bound** on the number of rounds.

| Reader | Gaps per window | Early credits | Early rounds | Late credits | Late rounds at least |
|---|---:|---:|---:|---:|---:|
| 132 | 204 | 387 | 208 | 218 | 605 |
| 144 | 262 | 618 | 265 | 285 | 503 |
| 146 | 215 | 409 | 219 | 233 | 571 |
| 148 | 255 | 622 | 255 | 275 | 515 |
| 151 | 247 | 552 | 249 | 262 | 522 |
| 157 | 224 | 462 | 228 | 235 | 570 |
| 158 | 237 | 560 | 238 | 253 | 541 |
| 781 | 177 | 246 | 192 | 184 | 612 |
| 782 | 230 | 434 | 234 | 243 | 529 |

For instance the ratio of rates at 146 is at least
$(409/219)/(233/571)>4.57$. The conclusion is about averages over
these windows. We have no inference of a monotone trend, cosmic
expansion or gravitational redshift.

## Can one nonlinear change of dates rescue every reader?

Suppose a proposed common duration account assigns the same date
to equal signed lengths **within a piece**. Allow any increasing
change of those dates, even a different one for each piece.
The following two pairs of windows have matching endpoints under
this rule. The indices count intakes starting at one.

| Intakes at 144 | Intakes at 146 | Credits at 144 | Credits at 146 |
|---|---|---:|---:|
| 76 to 77 | 76 to 77 | 1 | 3 |
| 640 to 642 | 573 to 574 | 4 | 1 |

Let $F_u$ be the larger mean duration per credit divided by the
smaller at reader $u$ over these two windows. Within each window
the duration cancels between readers. The ratio of mean durations
per credit at 144 and 146 changes from 3 to $1/4$. Consequently
$F_{144}F_{146}\ge12$. At least one varies by a factor of at least
$\sqrt{12}$. Uniform receipt clocks at independent fixed rates cannot
both work. The identification of equal phases as equal dates is a
premise of this comparison. Removing it allows further accounts.

Run **python -IBS read.py** here for both priorities. The drift test
is an additional analysis of the [nine books](962053.json.gz).
Neither clock has been established as proper time.
