# How many changes must a single link distinguish?

**Seven is the minimum for one full exchange at the calibrated colour
ratio.** Only zero and one whole parent give seven. Thirds need nine,
halves eleven and quarters seventeen. If the observers keep only the
sum after two independently chosen exchanges, thirds and wholes both
need seventeen. No independent seven-reading limit on this link has
been established.

[Design and choice ledger](DESIGN.md) · [Real-number implication](Shifts.lean) ·
[Exact replay](verify.py) · [Controls](test_verify.py)

## What the two observers record

Observer 1 reads the change of the outward electric value on 1–25
between opening and exchange. Observer 25 reads the opposite change.
They compare signs and group identical values over all 49 ordered
stock pairs. An observer needs no numeric scale to count the groups.
These are calculated sharp readings on new Level 1 preparations.
The [archived comparison](../catalogue_echo/README.md) covered a
different menu of 14 pairs.

Write $u,v$ for the weak responses relative to vacancy and $d=u+v$
for the nonzero double response. Let $c$ be the common colour response.
The possible stock readings are $S=\{0,c,u,v,d\}$. A full exchange
replaces the left stock by the right one. Thus the signed changes
are exactly $T=S-S$. The [ordinary service](../../../electric.py)
has changes $0,\pm u,\pm v$, all already in $T$. The counts include
zero and keep opposite signs distinct. They concern one sharp opening
and additive, nonperiodic link changes. With finite resolution an
undetected separation need not be zero.

## A single exchange

Assume $3c+d=0$ and use $c$ as one signed unit. Vacancy, colour and
double alone require

$$ B=\{0,\pm1,\pm3,\pm4\}. $$

Any new value brings its opposite, so at most eight changes imply
$T=B$. For each weak reading $x$, the changes $x,x-1,x+3$ must all
belong to $B$. Checking the seven candidates leaves only $0,1,-3$.
A weak reading of 1 would require its companion to be $-4$.
Thus $\{u,v\}=\{0,-3\}$. Conversely that pair gives exactly $B$.
[Lean](Shifts.lean) checks the lower count and the implication over
all reals, including equal and opposite-sign shares. It assumes
the listed exchanges and their sign reversals. The ratio matters.
With $c=1,d=3$, weak readings $(0,3)$ and $(1,2)$ both give all
integers from $-3$ through 3.

**Without colours** use only the 16 ordered pairs of vacancy, the
weak inputs and the double. For any finite nonempty set $S$ of real
numbers, the differences from its least element and their negatives
give at least $2|S|-1$ changes. Wholes give exactly three, halves
give five, and unequal nonzero shares give at least seven. This test
needs no colour ratio. Ordinary services alone give three changes for
both wholes and halves.

## Separate records and running totals

With $n$ independent choices, recording every increment gives
$|T|^n$ possible histories. This counts what the two observers can
write down, without assuming that the link itself stores a transcript.
If they retain only the cumulative change, it lies in the sumset $nT$.
For nonempty finite real sets, $|A+B|\ge |A|+|B|-1$. Increase the first
summand from least to greatest with the second fixed at its least, then
increase the second. Iteration gives $|nT|\ge n(|T|-1)+1$. Thus the weak
menu alone still has a unique minimum of $2n+1$ at whole shares.

For the full menu $T$ contains $B$. Two copies of $B$ sum to every
integer from $-8$ to 8. Adding $B$ again extends the interval by four
at either end without gaps. For $n\ge2$ the minimum is therefore
$8n+1$. The thirds assignment $(-1,-2)$ adds just $\pm2$ to $B$,
leaving every such minimum unchanged. Any other minimizer must have
each weak value integral in $[-3,1]$. Indeed, adding zeros keeps $T$
inside this integer sumset and repeating any shift $n$ times bounds
its magnitude by four. Differences to 1 and $-3$ give the stated
range. The sum $u+v=-3$ leaves only wholes and thirds, up to order.
Immediately undoing one exchange instead gives zero on every assignment.

| Weak readings | Ordinary shifts | Weak menu | All stocks | Two summed | Three summed |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0, −3 or reversed | 3 | 3 | 7 | 17 | 25 |
| −1, −2 | 5 | 7 | 9 | 17 | 25 |
| 1, −4 | 5 | 9 | 9 | 21 | 31 |
| −3/2, −3/2 | 3 | 5 | 11 | 31 | 47 |
| −3/4, −9/4 | 5 | 9 | 17 | 59 | 91 |
| −99, 96 | 5 | 9 | 17 | 73 | 167 |

The replay forms all distinct affine differences in $u$ with $v=-3-u$.
Only intersections of these functions can merge readings. There are
19 exceptional inputs. All others give seventeen one-contact changes.

## How the replay makes independent choices possible

Use release `20261203-electric-seams-v1`, seed 2026120113, Level 1.
The [chart reader](../../row_04/equal_visit/acquire.py) checks the
run manifest SHA-256
`dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`
and the local sphere SHA-256
`7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e`.

The sharp change rule needs only a fixed opening. To check **absolute
Gauss balance** as well, prepare two copies of the seven labels plus
six extra colour stocks, with the remaining 60 seats vacant. The total
is $12c+4d=0$. On a spanning tree avoiding 1–25, let each subtree send
its total charge out to its parent. The divergence equals each site's
charge and 1–25 opens at zero. Recompute that balancing field for each
assignment. These are distinct calibrated preparations.

Hold ordinary services and field updates. Permute the selected labels
to 1 and 25 by booked full exchanges on the tree. Exchange them on
1–25, then exchange the endpoints again by the alternate path
25–66–28–18–1, restoring intermediate stocks. Undo the preparation
permutation. The replay checks that every label returns and that the
only net change is the measured increment around the five-edge ring.
This circulation preserves all outward sums. The next choice can
therefore use the same stock inventory and add any increment again.
No automatic scheduling or free field wait is implied.

## Does a memory bound choose the law?

The [public capacity theorem](../../../../../../paper/tex_fragments/PUBLIC_RECORD_CAPACITY.tex)
bounds recoverable messages on a specified carrier. The count of
possible changes and the count of messages a sender can choose can
differ. Suppose the sender chooses a quiet input or either strict
orientation, without choosing the weak order. The reader sees only
the change. For whole shares all three outputs can be zero, so only
one message can be decoded without error. For any two nonzero shares
with $d\ne0$, the three supports $\{0\},\{u,v\},\{-u,-v\}$ are
disjoint, even for halves. The reader can decode three messages.
A journal retaining the inputs has a different capacity again.

**A6 remains open for the electric rule.** The proposed minimization
fails the [independence test](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#the-forced-or-chosen-test)
because we chose it after seeing the table. The
[entropy premise](../../../../../../docs/AXIOM_REFERENCE.md#L423-L444)
assumes a feasible space. It supplies no upper bound on this link.
The [archive writer](../../../coupled/electric_run.cpp#L99-L105)
checks the assigned zero and parent equality directly. Its signed
bytes are a storage format. A physical argument would have to bound
the distinguishable changes for this same comparison independently
or derive why it must minimize them.

## Reproduce

From the research root, append `--archive` to the first command for
the mounted release check.

~~~sh
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_01.shift_counts.verify
p=model/candidate_laws/reciprocal_seam/openwave/row_01/shift_counts
.venv/bin/python -B -m pytest -p no:cacheprovider -q "$p"
(cd Lean && lake env lean -DwarningAsError=true "../$p/Shifts.lean")
~~~
