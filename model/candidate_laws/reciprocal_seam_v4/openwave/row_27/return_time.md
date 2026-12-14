# One observer times a reply from the other end

**Observer 12 detects the first reply at count five on both preparations.** The reply strength changes. Giving 0 an entire sweep before answering moves the first signal to count seven. Waiting just one visit leaves the arrival unchanged. This is a test of the actual comparison schedule on two contacts between three observers.

**[How much of that interval could be travel?](../row_26/echo_energy.md)** The duration action and the boundary hypothesis give two upper bounds. A sampled relay can reproduce every timing bin even on a curved control.

[Recorded probabilities](return_time.json) · [Simulation](return_time.py) · [Integer trace checks](test_return_time.py) · [Conditional radius prediction](../row_26/prompt_balance.md#one-held-test-with-a-ruler-or-clock)

## What 12, 16 and 0 do

Use the same [reference and uniform preparations](../row_26/finite_surplus.md#two-readings), fixed exterior, release and Level 1 wiring as the entropy trial. The receipt identifies the archive and manifest. These are simulated follow-ups. Each observer counts continuing records from release. The active pair alternates between A on 16–12 and B on 0–16.

1. At launch 12 sends tag X or a uniform blank, as in the [first-arrival experiment](prompt.md). At count two 0 records whether its colour matches X. Holder 16 leaves no colour mark.
2. On a hit, 0 replaces its colour with tag Y or a uniform blank and records the reply choice. The tag settings X and Y are independent, each uniform over the twelve rays. The choice affects nothing on a miss. Separate copies wait zero, one or two ordinary visits after the hit before this replacement.
3. On fresh copies 12 tests for Y at each delay. Compare terminal match probabilities with the reply choice switched. Then subtract that difference for a blank launch from the difference for the tagged launch. Keep all launches. The miss contributions cancel because their evolution is identical between reply choices. Comparing the observers' labelled trial records afterwards suffices.

A blank can trigger the receiver. The double difference isolates the effect of the forward setting on the response to the reply setting. Identification here is statistical across trials. A single return of a colour is ambiguous. The detector at 0 consumes the incoming comparison and prepares a new signal.

| Preparation | Additional visits before reply | First count at 12 | Double difference |
|---|---:|---:|---:|
| Reference | 0 or 1 | 5 | .029695 |
| Uniform | 0 or 1 | 5 | .038862 |
| Reference | 2 | 7 | .027052 |
| Uniform | 2 | 7 | .034255 |

Every earlier reply contrast is zero. At .0001 absolute error per joint frequency the double difference has at most .0004 error. The first nonzero value and the between-preparation change are resolved at this precision.

## Why one wait disappears

After a hit, the first remaining visit A excludes 0. An immediate reply must traverse A,B,A while a reply made after one more visit needs only B,A. The first A preserves the sign of the pair 16–12. With two waits the reply misses B as well and requires three further visits.

Write p for the original B odd frequency, h for the hit probability and u for the simultaneous weight of a hit and odd A at the reply appointment. By the first-arrival identity, the unconditioned tag-minus-blank reply contrast is (h+3u)/12. For the tagged and blank launches respectively h is (5+3p)/12 and 1/3. By common colour symmetry take X to be the first colour. Applying the two factors I + i swap with normalization 1/√2, projecting onto the hit and reading the sign of A gives

| Wait | u for tag | u for blank | Double difference |
|---|---:|---:|---:|
| 0 or 1 | (1+29p)/48 | (1+9p)/36 | (1+21p)/192 |
| 2 | (11+83p)/192 | (31+99p)/576 | (1+11p)/128 |

The integer test checks both pure sign sectors. Linearity in p establishes the table on every stationary branch mixture. The detector simulation averages both sets of twelve rays independently.

## Which geometric identification fails?

If the two preparations were the flat and changed balls of the [inverse-contrast hypothesis](../row_26/prompt_balance.md), with 12 at the rim, 0 at the centre, equal proper volume, nonnegative enclosed mass, maximal lapse at the rim and a prompt radial reflection, the returned interval would have to increase by more than .48% on 12's clock. Equating the count-five comparison to that exact duration with one common tick and the same fixed delay would give a ratio of one. Those assumptions cannot all hold.

The released path has a scheduled, active receiver. A change of one visit in the reply procedure is already invisible in the earliest count. Even a .48% change of a five-count physical interval would be only .024 of one count. If counts specify arrival bins, two equal bins do not exclude that change. Identifying the proper region and the null propagation of one signal, including the receiver delay and angular direction, remains open. This result neither measures zero gravity nor establishes the time and bearing required by OW-27.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
python -B -m "$p.return_time"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_return_time"
~~~
