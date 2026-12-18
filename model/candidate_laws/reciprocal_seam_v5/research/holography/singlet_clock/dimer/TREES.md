# Can another launch restore the joint arrivals?

**2a · Sometimes.** Put the deposited electric readings
on the [two guides](README.md) with the negative at the
first home. The vacancy often arrives without the charge.
A different coherent input gives about 81% joint arrival
on the short line. On the long line, **every** input of
this sector confined to its first 40 homes gives less than
6.25% joint arrival at each of the first 300 local counts.
The bounds apply to a single question at a chosen stop.
They do not count first passages under monitoring.

[Question](TREE_PLAN.md) · [Contacts](trees.py)
· [Releases](branches.py) · [Records](branches.json)
· [All-input calculation](ceiling.py) · [Bounds](ceiling.json)
· [Checks](test_trees.py)

## What changes in the experiment

Retain the [two current preparations](FINITE.md#where-the-two-readings-go),
the negative and vacancy among neutral singles, the launch
support and the home and contact counts from release.
Compare two changes separately.

* **Electric readings.** Set each oriented link to the
  archived reading at its first end for the placement with
  the negative at zero. Verify the opposite sign at the
  other end. As controls use zero on each such link, the
  alternating price at $C=1$, and the changed law without
  electric price. In each priced case add three to the links
  on the route from zero to the actual charge in each
  alternative. This is the unique assignment for that
  exterior and those charges on the tree.
* **Side contacts.** Attach a neutral single at every
  distinct outside neighbour recorded at both ends in the
  registered data. Use its earliest parent along the path.
  Keep all other contacts held, including chords, to stay
  within the [tree release](../../../../SPEC.md#release-and-detection).
  For the alternating setting take the parity of the depth
  of the parent. Compare with a line control paying the
  extra prices as waits after its ordinary list.

Use the same [Level 202 manifest and records](../passage/README.md#who-compares-which-records)
and the [Level 4 preparation](../../../../preparations.json)
with manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`
and checked archive SHA-256
`bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`.
The [records](branches.json) name the homes, oriented
tree by parent seat, priority and both preparations'
reference readings. There are eight attached homes on
Level 202 and 89 on Level 4. A list grows from four to
five counts and from five to eight respectively. A side
home belongs to the region of its parent. For two distinct
seats take the distance between their feet on the line and
add one for each seat on a side contact.
The comparison uses unique tree paths. In particular,
a separation along the guide has no implied conversion
to geometric distance.

These are new preparations. Matching a set of electric
readings at one placement supplies neither the released
stock nor its natural incidence. The fixed exterior can
differ between settings. For example, each initially
zero link traversed by the negative increases the price
by $9/108$ **per subsequent count** while that charge
remains beyond it. Under the alternating preparation
the increases and decreases cancel every second seat.
Thus the two backgrounds expose the same moving charge
to different prices.

## What observers read

On a fresh copy at a selected count, ask where the negative
and vacancy are. Score joint arrival when both are in
the far region and at most three active contacts apart.
The [original thresholds](FINITE.md#where-the-two-readings-go)
are seats 8 and 48 respectively. Include side homes here.
The separate line-only tally omits them. The table gives
the two preparations in order of increasing phase gradient
at 11 and 60 contact services, respectively.

| Level | Links at launch | Line | Extra waits | Side contacts |
|---|---|---|---|---|
| 202 | alternating | .6639 / .7269 | .6629 / .7251 | .0680 / .0554 |
| 202 | deposited | .0060 / .0056 | .0034 / .0035 | .0033 / .0036 |
| 202 | zero | .0053 / .0046 | .0019 / .0027 | .0055 / .0060 |
| 202 | price removed | .6633 / .7275 | .6633 / .7273 | .0735 / .0585 |
| 4 | alternating | .7785 / .8151 | .6982 / .7587 | .0115 / .0084 |
| 4 | deposited | <.001 each | <.001 each | <.001 each |
| 4 | zero | <.001 each | <.001 each | <.001 each |
| 4 | price removed | .8482 / .8611 | .8485 / .8610 | .0125 / .0097 |

For example, on the Level 4 line with deposited readings
the first preparation gives 175 far charge replies,
16,428,857 far vacancies and **one** close joint arrival
in the respective banks of 16,777,216 simulated trials.
The second gives 183, 16,447,647 and zero. Zero successes
leaves positive probabilities possible. Each displayed
rate has simultaneous sampling error below .00073 including
rounding, using [the same bound](FINITE.md#resolution-and-replay)
over the questions in this experiment.

Opening side contacts changes the result even at the
original home counts of 44 and 300. For alternating links,
at both choices of clock the wait control gives over .60
for each launch and the side release below .08. Even a
single vacancy launched at zero among neutral singles
slows on the new apparatus. At 60 services on Level 4,
its far rate falls from .7062 with extra waits to .1863
with side contacts. Changing the tree also changes the
order. Loss of joint arrival alone would confound the
change in motion with the change in separation.

## Varying every source amplitude on the line

Keep the deposited reference links, sealed path order and
the specified exterior with the negative initially at
zero as reference. Allow any normalized coherent amplitudes
on all distinct placements in the sender, with the
corresponding link readings. Let $A$ include this input
space into the full sector and $P$ select far, close
joint reports. At stop $t$ write $U_t$ for the complete
return sequence followed by the required prefix. For
any input, including a mixture or one entangled with an
inert reference, success is bounded by

$$
\|P U_t A\|^2\ \le\ \|A^* U_t^* P^*\|_F^2 .
$$

Indeed the effect on the input is positive, so its largest
eigenvalue is at most its trace. Tracing out a reference
preserves the rate. This leaves no freedom to choose a
more successful phase within the stated bound.

On the 96-home path, propagate each of the 276 orthogonal
success rows backwards. For each of the five possible
remainders first reverse the corresponding prefix and
then whole lists. Sum squared amplitudes on each input
space separately. The [rounded upper bounds](ceiling.json)
give one row per count including zero, in millionths.

| Input seats | Largest upper bound | Count at peak | Upper bound at count 300 |
|---|---:|---:|---:|
| 0 through 15 | .000001 | 297 before rounding | .000001 |
| 0 through 31 | .000234 | 297 | .000207 |
| 0 through 39 | .062487 | 67 | .029101 |

On the 18-home path instead use the direct whole-sector
exponential at 44 counts to design a launch in the first
eight seats. Take a leading right singular vector of
the success map. The Collider columns give probability
.807151 on the deposited setting. The same amplitudes
give .086653 on alternating links and .528869 on zero
links. These are computed probabilities to six decimal
places. The first is a deliberately optimized response,
with no independent prediction of its size. This example
excludes extending the long-line bound to the short line.

The [persistence test](PERSISTENCE.md) also asks how often
those two readings remain close at each earlier count.
The best attainable rate depends strongly on whether the
observers keep watching the same copy.

## Numerical allowance for the upper bounds

Check every nonzero position of each sparse matching
against the two possible moves of each mark. If they
share a contact only the two whole exchanges are allowed.
Compute each entry independently with 100-bit balls from
the total electric prices before and after the charged
move. At distinct contacts use a neutral factor
$(1\pm i)/2$ when the vacancy is active. The midpoint
error is less than $10^{-14}$ and the comparison to each
stored complex entry is within $10^{-12}$. Allow
$2\,10^{-12}$ per entry. There are at most four entries
per row and column, so the operator error is at most
$8\,10^{-12}$ by the row and column sums.

Assume ordinary binary64 arithmetic with round to nearest.
Each output sums at most four complex products. Fewer
than 64 real operations contribute to either component.
Bounding each absolute error by propagating the sum of
absolute products gives a component bound of
$10^{-13}\sum_j |G_{ij}||v_j|$ for the computed gate
$G$ and input $v$, plus underflow. This exceeds twice
$64u/(1-64u)$ with $u=2^{-53}$. The absolute gate has
norm below five by sparsity. Allow $2\,10^{-10}$ total
norm error per unit input per multiplication, including
the gate error. Even adding $10^{-300}$ per real operation
for underflow gives negligible total error on this domain.

Unitarity bounds the error after 300 steps across all
276 columns by
$\sqrt{276}((1+2\,10^{-10})^{300}-1)<1.1\,10^{-6}$.
The positive squared-norm sums use fewer than six million
operations per entry of the table, with relative rounding
below $10^{-9}$ apart from underflow. The largest computed
Frobenius norm is below .26. Add $2\,10^{-6}$ to each
computed norm before squaring and rounding up to millionths.
The [independent checks](test_trees.py) regenerate the
complete table and verify the link constraints.

For replay, with [the module prefix](README.md#reproduce),
run both commands.

```sh
python -m "$m.branches"
python -m "$m.ceiling"
```
