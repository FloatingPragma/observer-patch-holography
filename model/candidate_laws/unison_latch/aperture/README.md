# A bit crosses the gate. What does the clock remember?

**Two spheres can agree on every load word through settlement and
give different forecasts for home 16.** With earlier signs fixed,
the next plus probability changes from 0.41616 to 0.06571. Only the
order of the two offers at an encounter between singles was reversed.
The hand at 6 retains that distinction and later travels to 16.

[Gate plan](PLAN.md) · [Eight settlements](response.json.gz) ·
[Active records](response.npz) · [Remote comparison](read.json) ·
[Clock plan](MEMORY_PLAN.md) · [Clock receipts](memory.json.gz) ·
[Clock records](memory.npz) · [Thresholds](thresholds.json)

## 1 · One repair comparison

Begin with ordinary Latch opening 202612743 on the twenty-home
sphere. During the second active write, 11 and 16 compare before
either goes on to meet 12 or 6. At the start of this local sequence
16 is vacant and the other three homes are single. The order is
fixed before the offers. Use the [same four-home comparison](../stock/README.md)
as in the ordinary sample.

Reverse the two values offered on each of 11–16, 11–12 and 6–16,
in that order, in all eight combinations. Arm 000 is an exact replay
of the ordinary settlement. Each combination has weight 1/8 conditional
on unordered offers and the other input streams under the symmetric
independent noise law. These controlled preparations share the first
write. Every run uses the [Latch law](../law.py) from initialization,
including all later feedback until consent. The [driver](acquire.py)
checks the Collider against a second legal order and compares all twenty
delivered histories. The eight runs give 44 active writes and 160 receipts.

## 2a · Can a pair outside the gate read the remaining distinction?

At 6 read its first local word. Separately, 10 records the incoming
load of 11 and 13 records the incoming load of 12 at their next
meetings. Neither outside reader needs a sign, the offers or the words
at 6. The [reader](read.py) uses the records after delivery. At 9 the
control reading of 2 always gives one.

| Arms | Word at 6 | Reports at 10 and 13 | Distinct pairs at this word |
| --- | ---: | --- | ---: |
| 100, 101, 110, 111 | 40 | (1,0) or (0,1) | 2 |
| 001, 011 | 30 | (1,1) | 1 |
| 000, 010 | 28 | (1,1) | 1 |

Thus the three probabilities at 6 are $p=(1/2,1/4,1/4)$ and the
outside comparisons distinguish $d=(2,1,1)$ possibilities. The joint
report is uniform on four answers. In nats the finite
[stock identity](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2222)
gives

$$
H(p)+\sum_i p_i\log d_i=\log4 .
$$

This verifies the exterior count with two other instruments. It
establishes the stationary **information** sum at the reference on
this finite alphabet. Changing only the earlier preparation while
keeping the independent fair splits cannot tilt those probabilities.

## 2a · Which distinction did the four answers miss?

Compare all later delivered active channels within each pair of
runs with the same early seat. Arms 110 and 111 alone split. The
difference is the third sign at 16, meaning the sign on write three.
Home 16 is **inside** the original gate. A zero in the archive means
no read. Adding this later symbol to the two outside reports yields
$d=(3,1,1)$ for this ensemble. The previous $p$ no longer maximizes
the enlarged sum. Its shortfall from $\log5$ is 0.020411 nats.
The mean log count is $\tfrac12\log3$. The actual conditional
entropy is $\tfrac34\log2$ because the three answers given 40 have
probabilities $1/2,1/4,1/4$. These are operationally different
alphabets. The distinction matters when choosing the boundary in
the gravity argument.

To check the size of the effect after finding that sign, vary only
one third-write detector input by 16 bisections. The [follow-up](memory.py)
settles 64 complete spheres, with 256 active writes and 1,280 receipts.
Each target uses the earlier outcomes of its own reference run. Home 5
reads before 16. The [checks](test_response.py) require the same first
two sign lists, the same words and the same instrument readings through
the target apart from the targeted signs.

| Home | 110 plus threshold | 111 plus threshold |
| --- | ---: | ---: |
| 16 | 0.416153 to 0.416168 | 0.065704 to 0.065720 |
| 5 | 0.130280 to 0.130295 | 0.130280 to 0.130295 |

The interval for the difference at 16 is **0.35043 to 0.35047**,
rounded out. The resolution comes from controlled uniforms in the
simulator. It does not describe the sampling error of ordinary trials.

The [independent path calculation](thresholds.py) is retrospective.
Home 6 resets after write one, records three unchanged loads at write
two and sends its hand to 16 at write three. Reconstruct the turns from
the offered values and words, and the link from the loop gradient,
using the declared drift and the free turn $\pi/(6\log3)$ in modular
units. Withhold all signs and closes from this calculation. Keeping
the idle turns gives 0.416162 and 0.065712. Resetting after the quiet
write gives 0.093731 for both. Keeping the free turn but omitting the
quiet port pulses gives 0.137763 for both. A predictor with access
only to loads and the same subsequent settings cannot give both
answers. Either a carried phase or equivalent information in the record
suffices here. This experiment cannot identify its unique storage form.

## 2b · Does this count select the local geometry?

Refit the [field ruler](../crossing/RULER.md) in every arm. With the same
units and isotropic round map, the **whole shell** has area 51.961524
in all eight point estimates. The total span of the numerical enclosures
is below 0.00000722. To resolve a difference $\log2$ in that span using
one positive conversion would require at least 96,088 nats per unit area.
The point estimates give no difference for any finite conversion. The
ruler tests a common action coefficient. On the assumed homogeneous
model that coefficient is the same by construction.

The sphere and the local boundary of the four-home experiment are
different surfaces. Neither a physical volume for the gate nor the
area of its local rim has been measured. This rejects assigning that
local count to the exact common whole-shell area with one constant
offset at equal volume. It leaves the local balance open. The first
comparison to seek is a local transverse survey at matched volume,
with the contrasts $\log2/\eta$ and zero predicted by the
[finite capacity test](../stock/README.md#what-would-test-area)
under its variation hypotheses.

## Reproduce

~~~sh
p=model.candidate_laws.unison_latch.aperture
python -m "$p.acquire" ../large-defect-collider
python -m "$p.read"
python -m "$p.memory" ../large-defect-collider
python -m "$p.thresholds"
python -m pytest model/candidate_laws/unison_latch/aperture
~~~
