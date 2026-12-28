# How much of the source can the pulse region remember?

On bounded opening 1501, the full paid books inside pulses 8–9 separate
the eight funding patterns into **six individual patterns and one indistinguishable pair**. A single relabelling-invariant
statistic identifies the same seven classes. Count the ordered pairs of
distinct tickets, or count ordered pairs of distinct issue and receipt
actions separately. The numbers differ, but each count determines the
full regional record on these eight preparations. Thus both event
conventions give exactly the same regional record entropy for **every**
exposure distribution on this support. [Native interval](../../README.md) ·
[Classes and counts](classes.json)

**2a and 2b · Named observers and records.** The eight source homes
first recover their funding from their own issues less receipts during
the source clearing. The later pulse is dated by 45 and 66. For each
selected ticket take both parties' dated entries, with local order,
door, payload and ticket identity. Joining an issue to its receipt gives
the identified-ticket order. Keeping two actions gives the other order.
Both use exactly the same paid tickets. An action path between two such
entries cannot leave the selected ticket interval and re-enter it,
because its projection would put that intermediate ticket between the
bounding pulse tickets. [Pulse preparation and two order conventions](../../README.md)

| Source masks | Member tickets | Strict ticket relations | Strict action relations |
|---|---:|---:|---:|
| 2, 3 | 599 | 131,798 on both | 524,999 on both |
| 6, 7 | 354 | 50,397 / 50,414 | 198,195 / 198,074 |
| 10, 11 | 596 | 130,064 / 129,815 | 518,179 / 517,080 |
| 14, 15 | 357 | 51,596 / 51,545 | 202,361 / 202,200 |

Members agree even by absolute ticket identity within each pair. Only
2 and 3 have identical complete regional records. For every other
class, the distinct count supplies a lookup of the full record on the
tested menu. Erasing all labels while retaining the order still
preserves those distinctions. On the other three registered intervals
(1500 pulses 7–8 and 8–9, and 1501 pulses 7–8), membership alone
distinguishes all eight patterns. No result here identifies the
information outside the selected books or beyond these preparations.

## Which observers can agree independently?

Homes **1, 82 and 434** together recover all seven classes from their
selected entries. No two suffice: only 434 can split 10/11, and splitting
14/15 then requires one of 82, 373, 588 and 665. The replay checks every
one of those pairs. If the member set is supplied as a reading too, each
of those pairs does suffice. These comparisons assume both parties know
which entries belong in the selected region. Determining the cut was a
pooled measurement. A separate instrument uses one ordinary entry at
home 19 and three at 1079 to forecast the class without consulting the
cut. Observer 5 receives their two reports at its own credit 1905 on
every tested 1501 placement. The same prefixes carry no placement
contrast on opening 1500. [Direct paid readout](local_readout/README.md)

Two disjoint teams, **{1,82} and {4,588}**, each recover exactly the same
six classes from their selected entries, without the member list as an
additional reading. They both merge 2/3 and 10/11. This is the finest
common algebra any two disjoint cohorts can recover from their own
parts of these books: one cohort necessarily omits 434, and even every
other home pooled together has exactly these six classes. The claim
concerns the recorded entries through clearance. Later communication
from 434 could give both teams the seventh distinction.

## Entropy after conditioning on the ticket set

Let K be the observed member set and R the full regional record. In the
original exposure, count how many of the three variable switches are on
(mask bits 1, 4 and 8). Each even count gives its pattern probability
(1+t)/8 and each odd count gives (1−t)/8. Each of the four distinct K values retains
probability 1/4 and contains one even and one odd setting. Given K,
the full books recover which setting occurred on three pairs and lose
that distinction on the remaining pair. With q=(1+t)/2 and binary
entropy h in nats, the chain rule gives

    H(K) = ln 4
    H(R | K) = ¾ h(q)
    H(funding | R) = ¼ h(q).

The optimal two-disjoint-cohort algebra has entropy ln 4 + ½ h(q). Its
additional loss relative to the full region is ¼ h(q). These identities
follow by counting the resolvable binary fibres of K. They also give
an exact data-processing comparison. Against any interior reference
q₀, the funding distributions have relative entropy D(Ber(q)‖Ber(q₀)).
The full region retains ¾ of that distinguishability, the two teams'
common reading retains ½, and membership retains zero. In each case
condition on K: a resolved pair contributes the binary relative entropy
and a merged pair contributes zero. Disjoint means the teams use
different homes' books; their readings share the same preparation.

The finest event algebra common to the source homes and the entire
selected region is precisely the seven classes. Every question the
region can answer is a union of its classes, and the funding records
determine each class. A coarsening can lose source information only by
merging these classes. This computes a Shannon entropy of the commuting
records for the chosen exposure. Its identification with matter entropy
in a gravity theorem needs an independent implication.

## What area reading would stationarity require?

Suppose the three resolved source transfers and the blind transfer are
independently admissible variations at the same **proper spatial
volume**, the full regional entropy is the relevant one, and a common
nonzero coefficient η normalizes the boundary area. For a pre-existing
area reading per placement, moving probability δ from an odd to its
paired even setting changes the mean area by δ(A_even−A_odd). On each
resolved pair the entropy derivative is ln[(1−t)/(1+t)]; on 2/3 it
vanishes because the total mass of that class is fixed. The equation
dS + η d⟨A⟩ = 0 requires the following normalized area differences at
t=1/2.

| Transfer, odd → even | Required η(A_even−A_odd) | Ticket-order change | Action-order change |
|---|---:|---:|---:|
| 3 → 2 | 0 | 0 | 0 |
| 6 → 7 | ln 3 | +17 | −121 |
| 10 → 11 | ln 3 | −249 | −1,099 |
| 15 → 14 | ln 3 | +51 | +161 |

A monotone function of either relation count in either orientation has
at least one normalized gap ≤0 among the three resolved pairs. Its
maximum absolute discrepancy from the required gaps is at least **ln 3**
per unit probability transfer. At uniform exposure t=0 every required
gap is zero on that reference. The bound follows from the measured
partitions and signs without a length scale. These numbers test a proposed
area dictionary. They also distinguish two regional entropy choices:
on the same 596-ticket 10→11 transfer the optimal disjoint-cohort
entropy requires zero normalized area change, while the full regional
entropy requires ln 3 at t=1/2. Neither inference supplies a physical
area. An independent
ruler must match proper spatial volume, area and source on these cuts;
fixing all pairwise source marginals would also restrict the permitted
transfer directions. [Fixed-volume theorem](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/FixedVolumeRulers.lean)

Run `python3 -I -S -B replay.py` with Python 3.10 or later.
[Reader](replay.py) · [Scope of the test](PLAN.md)

[An internal copy](local_access/README.md) tests which distinctions survive erasure. [Two opposite changes](volume_control/README.md) test the area prediction when the constraint is on mean volume.
