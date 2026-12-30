# Can the signal occur without setting the source?

Yes. On the [stock-four opening](README.md) there
is a sufficient condition on **202 other first doors**.
Leave 7133 free. Whatever every other worker on the sphere
does with its own first door, the same six receivers can
each identify 7133's choice. This works from Level 6 to
Level 202. The number of fixed doors came from removing
conditions in a finite calculation. No relation to the
number of subdivisions was assumed.

This is [level-indexed repair v0.1](../../../../SPEC.md).
The final law remains open. The conclusion identifies
a source choice in a specified neighbourhood. A reading
elsewhere with the same two counts can have another cause.

[Predictions](BLIND_PLAN.md) · [Local conditions and native runs](blind.py) ·
[Books](blind.json.gz) · [Integer calculation](packing.py)

## 2a · A check without looking at the source

In the first 4,096 homes use the [listed registers](blind.py)
and their first doors from seed 32001. On the ordinary
opening every worker can verify its setting by its first
actual issue. The source is absent from the list. The
condition can be checked without any of the later replies.

Each detector uses only its own book and its appointed
local credit. Count replies until the next issue. If there
are three, complete the three purchases and count again.
The predictions for the source's **first paid door** are

| Replies | First paid door at 7133 | Missing later at the first two-job turn |
| --- | ---: | ---: |
| 2 | 1 | 7108 |
| 3 then 3 | 0 | 7122 |
| 3 then 2 | 2 | 7134 |

The source reads its first paid door from a separate
original. This is inference of an earlier choice. The
detectors agree on one signal per opening.

| Complete Level 6 seed | Each of the six read | Predicted first door | Source's own issue |
| --- | --- | ---: | ---: |
| 71107 | 3 then 2 | 2 | 2 |
| 71108 | 3 then 3 | 0 | 0 |
| 71109 | 3 then 2 | 2 | 2 |

These [fresh trials](BLIND_PLAN.md) fixed the 202
surrounding doors. All other doors, including the
source, came from the listed draw. Both independent
work orders agreed in each trial. The draws covered
two of the three symbols. The controlled source
test above and the finite calculation below cover
all three.

## 1 · Why the conditions suffice

Start with the directions within eleven working contacts
of the 23 stations in the route test. Drop settings that
cannot affect the enclosed counts, then try freeing the
others individually from the outside in. Keep a setting
if the intervals no longer certify the reading. This
search proposed the list. It gives no minimality result.

The [check](packing.py) verifies the list from scratch
for all three source choices and both receiver orders.
It uses the recursive Level 202 side addresses and counts
missing jobs in reverse cyclic order. For a payer with
first side $h$ and cumulative missing count $m$, the
number omitted on side $k$ equals

$$
\left\lfloor\frac{m+2-((h-1-k)\bmod 3)}{3}\right\rfloor.
$$

At every turn the paid sides advance the ready door
by precisely the negative of that turn's missing count
modulo three. Thus the missing sides fill one continuous
backward sequence even across full turns. For a free door
use the floor and ceiling of $m/3$.

The lane that pays first uses its three extra units
immediately. It then passes on the cumulative number
of missing inputs. The other lane absorbs the first
three misses before passing on any. In both cases the
outgoing shortage is monotone in the incoming counts.
Collectors miss each time. At each outer contact
bound the accumulated misses between zero and the
number of possible transmissions so far.

The intervals agree on every needed incoming side
through the relevant prefix. Reconstruct the local
payment directions at those stations and compare them
entry by entry with the original native books. The
calculation verifies those records. It supplies no
additional detector or measure of time.

## 2b · How many separate groups can agree?

Number the $M=20\cdot4^{L-6}$ blocks of 4,096 homes
in subdivision order at level $L$. Keep each block
whose index is divisible by 257. Its physical offset
is then a multiple of 257 so the same local homes
collect. Discard any block containing a protected
home. At least

$$
N=\max(0,\lceil M/257\rceil-7)
$$

blocks remain. A register $u$ in the test becomes
$8192b+u$ in block $b$. The same six subdivisions of
a triangular home give the same ordered inside doors.
The relative order of the internal payer names is
unchanged. No used register has a side outside its
block. The proof already allows every exterior input
within its service limit, even if nearby blocks
interact. Source marks do not affect these payments.

Consequently any choices at the $N$ sources can be
read together under the stated local conditions. This
is a deterministic construction. It requires no
distribution of first doors and no common clock.

### An explicit random-opening comparison

Now **assume independent uniform first doors** at
each register. Each particular specified source choice
together with its surrounding condition occurs with
probability $p=3^{-203}$ in each block. This counts
only one sufficient configuration per symbol. The
events depend on disjoint first doors. At Level 202,
$N p$ exceeds $10^{20}$ for each symbol.

For a fixed symbol, the chance of no example in
$\lceil1/p\rceil$ blocks is at most
$(1-p)^{\lceil1/p\rceil}\le e^{-1}<1/2$. Grouping
blocks and taking a union bound, the probability of
missing any of the three symbols is at most
$3\cdot2^{-G}$, where $G=\lfloor N/\lceil1/p\rceil\rfloor$.
At Level 202 the integer check gives

| Assumption | G |
| --- | ---: |
| Independent uniform choices | 109,456,224,671,761,589,430 |
| Each required choice has conditional probability at least 0.28 | 46,551 |

For the second row reveal the required first doors
block by block in a fixed order. Require the lower
bound at each reveal given every preceding history of
positive probability. The product then gives at least
$0.28^{203}$ even conditional on earlier failures,
so the same grouped bound applies.

These are probabilities under supplied distributions.
The executable seeds are deterministic examples. This
calculation gives no occurrence rate for an unknown
initialization, no lower limit on the size needed for
a particle and no identification of these signals with
electrons. In particular the first level at which the
uniform bound gives a full group, 169, is a feature of
a conservative bound. We observed the signal at Level 6.

Run `python blind.py --read` and `python packing.py`
here to check the readings and bounds. Run
`python blind.py` for a native replay of all three
complete spheres and the reversed work controls.
