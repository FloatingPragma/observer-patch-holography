# Can the clock run during the charge flight?

**2a · Yes on a controlled tree.** D now runs its counter alongside
the moving charge. The charge continues to evolve through every
reset. H and Y recover the distribution of tick dates and the
material replies at the resolved dates. The replies agree with
all 1,254 comparisons on each of the [two previous clock banks](../README.md).
Shifting the assignment by one comparison fails 1,778 of the
2,508 checks. Both earlier predictions use the same new readings.

[Plan](PLAN.md) · [Hardware](apparatus.py) · [Counts](run.py)
· [Inverse](decode.py) · [Comparison](compare.py)
· [Tests](test_simultaneous.py)

## Three arms in one release

Use the [same two paths and archive pins](../README.md#which-records-are-matched)
and add the following chain in DBACXZHY order. The first
home in each row is on the original guide. The remaining
eight are outside it. On Level 202 add 1597150000 to each
address. The saved records include the enrollment priorities.

| Run | Attachment | D, B, A, C, X, Z, H, Y |
|---|---:|---|
| [Level 202](L202.json) | 1162 | 1141, 1143, 1140, 808, 832, 788, 791, 789 |
| [Level 4](L4.json) | 3584 | 2560, 2563, 2561, 3586, 3598, 3599, 3597, 3594 |

On each copy the original guide runs in its sealed order and
the counter uses the [two-round rule](../../TICKS.md#what-the-observers-do).
Use one neutral at D among vacancies through Z and zero fields
on this arm. The choice of active clock contacts is supplied.
Hold the attachment and ZH exchanges off, with zero bridge
fields. H starts with charge +1 in thirds, Y with a neutral.
Give HY one pulse before starting the flight. Its exchange
stays off until the stop. Each intervening comparison pays
the electric prices on all retained links. The control that
removes the price changes only the material arm.

The three parts have fixed inventories. Internal exchanges
leave both bridge fields unchanged. On the accessible words
the generator is the sum of the three generators on their
own factors. A sharp counter reading projects only its factor.
Consequently a motion sequence and an HY phase may be combined
exactly at each realized stop. The tests compare the oscillator
with the two-state exponential at every field and check the
joint counter block at three fields. Enabling ZH exchange
breaks this block.

Choose 01 or 0001011 by an independent fair setting for each
pair, using the same word in its two rounds. Their combined
cost is even. For Level 202 begin the counter 28 visits before
the launch and stop at its first tick. Even the shortest pair
takes 46 visits. On Level 4 start together and request tick
three. The bank ends after 80 or 320 shared comparisons
respectively. The missed fractions are .39589 and .52484.
Keep the misses. On separate copies allow one more material
comparison for the odd dates. No extra service for reading
out the clock enters the material interval.

## Dating a stop without the field label

Use the [Collider columns](columns.json) for the initial HY
field $f=0,-1,\ldots,-84$ on separate prepared copies. These
are calibration settings. The archive supplies no such field
scan. A move changes the field to $f-1$, giving relative
phase $-(1-2f)/108$ per matched comparison. At a stop after
$2t$ comparisons let its phase be $z_f^t$. Each setting now
has its own contrast. Calibrate with the immediate Y reading,
a terminal delay, and two idle comparisons. Use the
[coarse and repeated phase measurements](../README.md#calibration-and-finite-precision)
on both delays. Choose the integer terminal delay nearest a
quarter turn for each field. Use the better separated of the
two four-reading windows in five calibration answers. Conjugate
orientations give identical answers to the real inverse.

Let $w_t$ be the probability of the indicated tick at $2t$
and $p_t$ a terminal material probability. Divide each complex
difference by its own immediate difference. As in the
[paired scan](../README.md#a-clock-reading-that-cancels-the-unknown-waiting-law),
the reference and joint readings give

$$
 \sum_t w_t z_f^t,\qquad \sum_t w_t p_t z_f^t.
$$

Stack real and imaginary parts. Solve both systems by a checked
left inverse. Retain the ratio only where the reference is
bounded above zero. The decoder sees the shuffled calibration
and terminal frequencies, the size of the bank and the number
of trials. It has no field, timing or material key. Timing is
in matched comparisons on this tree. Fewer than 80 settings
cannot give a left inverse on the full 160-column bank.
Copying the HY position after the opening or removing the
idle price everywhere loses the fringe.

## Resolution and comparison

Use $2^{51}$ grouped trials per question and the
[same sampling and rounding bound](../README.md#calibration-and-finite-precision)
for fewer than 120,000 new frequencies. With terminal cosine
magnitude below .6 use .8 as the sine lower bound. Double
the resulting complex error and divide by the measured
immediate magnitude, above .8, to allow for its normalization.
The true normalized magnitude is at most one. Carry the node
errors through the powers, then multiply componentwise
allowances by the absolute left inverse. Both maximum row
sums are below three and both residuals below $10^{-10}$.
The coefficient radii are below $7\,10^{-7}$. The missed
fractions and the independent return-series calculation
check the reconstruction of $w_t$. The new and earlier
sampling budgets of .005 each cover their comparison at 99%
or better.

For each of three material settings use the localized
charge and vacancy positions and joint arrival, plus both
positions on four [linear response preparations](../LIMIT.md).
Compare 33 answers at each of seven short and 31 long dates.
The first two positions are measured in units of path span.
The largest probability radius is below .0028. The clock
resolves the opposite signs on the alternating Level 4
line. Its upper-branch responses are 10.01 and 9.97 within
.15. This instrument alone leaves their difference unresolved.

**2b · Scope.** The one-tree test removes the earlier
one-list-per-pair correspondence. It retains a prepared
field scan, controlled isolation, appointment of clock
operations and matched local counts. Agreement at these
counts does not select independent proper time, establish
a gravitational source or identify an intrinsic mass.

With the [pinned environment](../../../dimer/README.md#reproduce) run

```sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.singlet_clock.source_time.motion.simultaneous
python -m "$m.apparatus"
python -m "$m.run"
python -m "$m.compare"
python -m pytest -q --noconftest -o markers=collider -o consider_namespace_packages=true --pyargs "$m"
```
