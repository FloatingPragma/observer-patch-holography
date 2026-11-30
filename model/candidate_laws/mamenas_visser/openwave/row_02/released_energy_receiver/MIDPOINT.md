# What a midpoint work reading changes

On the two archive-selected level-202 routes, an observer can read the two
finite work ladders at the end of the supplied receiver passage. With a
coherent store they return to their initial labels. Recording any nonconstant
grouping of the store's seven midpoint labels gives some starts with a changed
terminal store. On accepted arrivals, the only groupings that preserve the
terminal sign, store and line records give a single midpoint answer. [Coherent
store acquisition](coherent_store.py) · [Midpoint comparison](midpoint-work-read.json)

The source is the marked stock from the center at booked sweeps 48, 500 and
1,000. The replay checks all 24,000 archived center detector bits. The two
routes, 10 → 0 → 7 and 10 → 0 → 1, and their saturated seam bookings come
from the matched-clock comparison. The supplied store starts at $(8,4)$.
The first coordinate records shifts in the clear ladder and the second in
the marked ladder. The computed alternatives leave the first public sign,
both contacts, the alignment and inverse, and the terminal meter fixed.
They insert a deterministic classical record of a group of midpoint words
after the forward alignment. [Frozen routes and inputs](long-native-work.json)

For a fixed source line and first sign, let $A_{z,k}$ be the finite
continuation amplitude from midpoint work word $k$ to terminal record
$z$. The terminal record contains the second sign, destination, three
local clock lines and two work labels. If the observer records the group
$G$ of the midpoint word, then the joint record probability is
$p(z,G)=|\sum_{k\in G} A_{z,k}|^2$. Distinct readable groups add as
probabilities. Returning the store in every event therefore requires each
group's sum to vanish at every changed terminal label. The replay checks
all 877 partitions of the seven words and compares the two endpoints of
the enumeration with the coherent and fully resolved receiver laws.

| Computed observer probability | Route 10 → 0 → 7 | Route 10 → 0 → 1 |
| --- | ---: | ---: |
| Smallest changed terminal store over informative groupings and held source mixtures, per start | 3.10% | 1.75% |
| Smallest changed terminal store on an arrival over groupings that distinguish accepted midpoint words and held mixtures | 6.41% | 3.50% |

All groupings give the one-quarter arrival probability. Four nonconstant
groupings on each route preserve the accepted terminal law to numerical
precision. Each keeps the five accepted words $(8,2)$ through $(8,6)$
in one group. The additional words $(6,4)$ and $(7,4)$ occur on
failed arrivals. The record can therefore distinguish some failed starts.
Every accepted start gets the same group label. Before the second contact,
the branch that can reach the receiver has the mark at the relay. Its
forward alignment acts within the marked sector and leaves the clear
work label fixed. Comparing the first-sign branches separately also
excludes a nonconstant grouping that returns the store on all events in
that branch. These finite probabilities concern the supplied lift and
projective grouping. Physical control and reset work and independently
calibrated longitudinal momentum remain separate premises.

Replay from the repository root using the center snapshot from the
1,000-sweep run and the topology from the linear pilot. The small files
are available to an authorized S3 reader. [Archive guide](../../../../../../docs/research/LSS202_DATA.md#1000-sweep-archive)

```sh
ROOT=s3://oph-lss202-484819296236-us-east-1/runs
aws s3 cp --region us-east-1 "$ROOT/20261130-c091c67393-visser-10m-1000sweep/center.records.json" .
aws s3 cp --region us-east-1 "$ROOT/20261130-48sweep-iqYe4d-linear/pilot.topology.npz" .
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.released_energy_receiver.midpoint_work_read \
  center.records.json pilot.topology.npz
```
