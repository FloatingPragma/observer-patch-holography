# If the source passes the parity test

**OW-14 · 2a.** The [bridge](BRIDGE.md) still misses the opposite
minimum on more than 98% of charge switches when the source is only
[parity-selected](SELECTOR.md). The ideal lines are needed for the
**calibration**. Fresh inputs may be mixed or coherent within the
specified signed sector.

| Switch | Weight on other source lines below | Opposite minimum given switch below | Destination price above |
|---|---:|---:|---:|
| N → P | .01356 | .017 | 3.968 |
| P → N | .01916 | .016 | 3.503 |

[A separate phase comparison](reference_phase.md) resolves relative
shifts on an active link. A uniform shift per charge across the whole
neutral system remains invisible.

**2b.** Use the [same ten World homes](../baryons/GUIDE.md), job
`20261216-v5-r13952-02`, shot zero. The [check](test_accepted_transfer.py)
matches the manifest and addresses in both receipts. Supply the same
preparations, isolation and detectors. Qualify an ensemble by its
selector rates including uncertainty. On fresh copies draw the same
independent initial delay with link 8 parked. Omit the selector mark.
Run A, B, C, D on the holders' matched clocks, including waits. At C
open 8 once and keep the sharp switch flag at 1557806862. Keep all
misses in the trial counts. Test the price on switched copies by the
bridge's second independent delay and four-layer measurements.

## One bound for the joint and switch rates

Use the [residual assumptions](UNIFORM.md#finite-bound-and-replay).
The initial delay leaves a mixture of the exact sweep lines plus an
error of trace norm below $e=.000121$. The same allowance covers
evaluating selector loss on the computed columns instead, as their
combined column error is below .00002. Apply the selector budget to
the **exact** diagonal weights to obtain the first column $w$.
The disjoint phase disks and isolated price minimum matter here.
Unresolved degeneracy would require a bound on the entire block.

Let $R$ be the switch effect and $M$ the joint effect of switching
and reaching the destination minimum. For any input
$0\le M\le aR$, $R\le hI$. Indeed only 54↔45 can switch, with
probability $h$. That image lies in the corresponding pair sector,
where the destination line has weight $a$. On the exact source line
write $r$ for switch probability, $d$ for joint probability.
The [separate coherent calibration](BRIDGE.md) gives $d<.000111$,
$h<.502$, with .0001 error per raw frequency relative to the ideal
lines, including preparation error. The test rounds $r$ down and $a$
up separately, allowing any covariance.

To test a proposed fraction $f<a$, use $M-fR$. Its norm is at most
$ha$. The source line contributes at most $d-fr<0$, and any other
input contributes at most $(a-f)h$. Thus

$$
\langle M-fR\rangle\le (1-w)(d-fr)+wh(a-f)+eha<0.
$$

The same contaminant contributes to both rates. The switch rate is
at least $(1-w)r-eh>.034$. The last column is
$(1-f)d_1+fd_0$ rounded down after the .0011 price allowance, using
the destination's next and lowest prices in radians per sweep.
Allow another .0031 for the finite delayed price reading before
sampling error. The price includes the parked companion and does not
identify a separate rest mass.

## A comparison entirely within the destination

Compare switched copies with fresh parity-passing copies prepared
directly in the **destination** arm. Finish D and park contact 8 on
the switched arm. Start both price trials at a sweep boundary with
independent delays and the same four-layer meter. Subtract the
[selector ceilings](selector.json) 3.02853998 P and 3.28775655 N
from the unrounded lower bounds above. The excess exceeds **.9400**
N → P and **.2158** P → N. Any common additive price within that
destination cancels, including the parked companion's charge offset.

The ceilings include the reference delay. Deduct .0031 for the
switched delay and .001 per price for readout. The margins still
exceed **.9349** and **.2107** radians per sweep. This requires
absolute errors at most .00004 in each odd rate and mean of
$E_j^2/36$, conditional on the retained flag for switched copies.
The eight odd and 36 scaled electric coefficients sum to less than
25. Keep the registered coefficients fixed and include any detector
bias in the error budget. This tests excitation after a switch,
leaving the work to produce it and the isolated mass ordering open.

**Control.** Without the initial delay, the weight cap alone fails.
Pull the opposite line back through the switched branch, remove its
source-line component, normalize and add in phase. Contamination
weights .013 N and .019 P give conditional fractions above .022
and .021. These control inputs need not pass the parity test.
Without the calibrated fringe, the pair-sector bound $a$ still holds
but does not by itself give the table.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_14
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_accepted_transfer"
~~~
