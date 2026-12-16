# What can one holder learn by waiting for the charge to return?

**On nine guides a single holder can distinguish the six calibrated cases
by its return probability after five local writes.** In 108 simulated
comparisons the selected case predicts the separation of the two closest
lines. On the 36 uniform settings the holder can also recover the gap
without a list of allowed field strengths. The rest energy common to
both lines remains free.

[Counts and predictions](sharp_return.json) · [Reader](sharp_return.py) ·
[Checks](test_sharp_return.py) · [Interval certificate](test_sharp_interval.py) ·
[Table](mass_table.csv)

## 2a · One preparation, one question

On the [nine paths](spatial_gap.md) of Level 202 r13952, campaign
`20261213-v4-r13952-01`, release `20261203-electric-seams-v1`, seed
2026120202, shot 0, use the last eight holders numbered from zero.
The manifest SHA-256 is
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
The archive supplies the wiring. Start a simulated follow-up after handoff.
Put the lower on seat 4, the other seven seats vacant, with the same
balanced electric exterior as in the [guide extract](spatial_inputs.json).

Holder 1370899719 on entry 1235 asks whether it still holds the lower
after m continuing records of its own. Each trial ends with that question.
Earlier stops use fresh copies. Use the same seat in every other entry.
Write Rₘ for the unconditional yes probability. These are numerical
probabilities. A single trial gives one bit. Estimating a probability
to the resolution used here would require many trials.

## 2a · Identify a profile from one return rate

The supplied alternatives have equal even-seat prices. The four odd
seats cost a further ±d times the indicated signs. The [local exchange](../../SPEC.md#the-local-comparison)
has strength π/4 and alternates even and odd bonds. For each option
calculate both the return and the [nearest phase separation](gap_current.md)
at the specified repeat pitch. The decoder receives only R₅, then checks
R₆ separately. The four temporal ports stay out of both calculations.

| Odd signs | d | R₅ | R₆ | Full split, radians per two writes |
|---|---:|---:|---:|---:|
| ++++ | 3/108 | .125632931 | .062837481 | .050017198 |
| +−+− | 3/108 | .124014837 | .061286374 | 0 |
| +−++ | 3/108 | .124020345 | .061259415 | .016647725 |
| ++++ | 9/108 | .130632139 | .065508313 | .150042592 |
| +−+− | 9/108 | .116367778 | .052091328 | 0 |
| +−++ | 9/108 | .116425023 | .051869598 | .04935398 |

**Why write five is the first possible stop for this question.**
The last two patterns differ only at seat 7. A returning history must
sample the contact 6–7 and get back to 4. The first such history is
4,5,6,6,5,4. Staying at 6 already probes the contact. Up through write
six no return can have waited on an unpaired end. After removing the
common price on complete pairs, reversing every electric sign conjugates
each returning amplitude since every return has an even number of hops.
The rates therefore cannot identify the sign. At write seven a wait at
the end becomes visible and the reversal check fails.

The 128-bit interval check starts from integer squared fluxes on all
108 guides and settings. It separates the six predictions by more than
5.50·10⁻⁶ at write five and 2.695·10⁻⁵ at write six. Each match allows
10⁻⁸ absolute rate error and 10⁻¹² numerical error. Reject a missing
or ambiguous match. The predicted gaps agree with the reserved ports
within 10⁻¹² radians, inside their 5.66·10⁻⁷ allowance. The 108 cases
repeat twelve settings across nine sets of wiring. The menu is supplied.
For a new profile keep the [broader comparison](blind_gap.md).

## 2a · Recover a continuous gap on the uniform family

There is a separate inversion with no discrete strength input. Assume
equal hop probability p and the [two-contact action](../row_02/three_cells.md).
Remove its common phase. In cell pitch k the determinant-one matrix M
has half-trace a + p cos k and the relevant diagonal z + p exp(±ik),
where |z| = 1−p and Re z = a. The return amplitude is the constant
Fourier coefficient. After one sweep it is z. After two, use
M² = 2(a+p cos k)M−I to get 2az + p²−1. Thus

    R₂ = (1−p)²
    R₄ = (1−p²)² − 8p(1−p)a²
    cos δ = p + a
    inverse phase curvature = sin δ / p

The short branch of the registered gate has a positive a. Check the sign
on a separate coherent equal plus launch at 2 and 4, with matched
electric writes. At write two seat 4 should read (R₂+p²−2pa)/2.
It reads .00015634 or .00140572 against over .498 for the other sign.
The sign check requires a phase reference. The two sharp returns alone
determine only |a|.

| Fields | Half-gap δ, radians per sweep | Inverse curvature, sweeps per squared cell |
|---|---:|---:|
| −1, −2 | .025008599 | .050015341 |
| 0, −3 | .075021296 | .149992459 |

Allowing 10⁻⁸ per return, the weak and strong half-gap errors are below
3.04·10⁻⁷ and 1.02·10⁻⁷ radians respectively. On the uniform boxes
.4996 < p < .5 and .497 < a < .5, the absolute derivatives of p+a
with respect to p at fixed R₄ and to R₄ at fixed p are below .251 and
.504. Also |dp/dR₂| < 1.001. Propagate through arccos on each box.
On the other 72 settings even the lower corner for p+|a| exceeds
1.000248. This exceeds the allowance for the modulus of z. Reject
the uniform interpretation there. Never clip that result to a zero gap.

## What remains unmeasured

Adding λ per lower to every contact layer, including waits, multiplies
the amplitude at write m by exp(−imλ). All the probabilities above and
the [kick measurements](directional_kick.md) survive unchanged. The
[control](test_sharp_return.py) changes the price by 2.37 per write.
A price difference can be measured in these units. An absolute rest
assignment needs a comparison that changes under this shift, for example
a calibrated energy debit for admitting the charge with its supplier
and exterior both included. A conversion of ticks to seconds alone
leaves this freedom intact.

Run from the repository root with
`.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference.sharp_return`.
