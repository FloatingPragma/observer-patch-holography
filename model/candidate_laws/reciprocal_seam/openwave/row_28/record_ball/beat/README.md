# A uniform colour beat with a varying hand signal

The [three-frequency test](../recovery/clock/README.md) uses these two booked exposure counts. It grants the hand every cell transition.

**Observer 0 can predict the next colour reading and the other hand's signal from three local signs.** The pair advances by π/6 in phase each time. Its normalized hand signal rises from zero to one. That signal measures how fast a population is changing per unit of booked exchange exposure. Interpreting it as a proper clock ratio needs an independent comparison.

[Recorded comparison](record.json) · [Calculation](measure.py) · [Controls](test_beat.py) · [Archive extract](archive.json)

## A prediction on the same pair

Use the [two-colour preparation](../README.md) at a = 1597151118 and b = 1597151106. Start with 1,2. Keep their exchange on, with other contacts parked. Stop independent copies at four equally spaced exposures. On the two orders the measured sign Z at a is diagonal with entries 1, −1. The exchange generator (I−S)/2 gives Z(s) = cos s. It has gap one in exposure units. This makes the four [existing preparations](../record.json) at settings 0, 1, 3 and 4 equivalent to stopping the same evolution. The additional hand and signal tests use matched copies. The experiment is a retrospective check of calculated probabilities.

For step t on the positive branch 0 < t < π and nonzero second reading, take

    c = (Z₀ + Z₂)/(2Z₁) = cos t
    Z₃ = 2c Z₂ − Z₁
    N₁ = (c Z₁ − Z₂)/√(1−c²).

The first three signs 1, 0.8660254038 and 0.5 predict **Z₃ = 0** and **N₁ = 0.5** to ten decimal places. The [32-visit hands](../test_joint.py) at k = 1597151113 independently read two final quadratures per arm. For each arm take the argument of X−iY, divide by 32 and take its tangent. The difference between arms divided by 2 tan(1/32) sin(1/4) gives N. No phase winds on these preparations. The four values are 0, 0.5000000001, 0.8660254037 and 1. The three advances of atan2(N,Z) agree with the inferred step to within 10⁻⁹ radian on the rounded inputs. This is a numerical check with no detector sampling uncertainty estimated.

Indeed N(s) = sin s = −dZ/ds. Changing every step to 2π−t preserves the four Z readings and reverses the signed slopes at those readings. Erasing the order phase immediately after the third stop on fresh copies preserves all signs so far and sets the instantaneous slope to zero. The next sign becomes **√3/4**. This distinguishes a continuing coherent preparation from an unread mixture.

## What the catalogue actually recorded

The [Collider reader](https://github.com/muellerberndt/large-defect-collider/blob/deb493ac9f6f5254f396dbd8542d3504dab01194/docs/LSS/observer-record-reader.js) identifies **one** acquired hand among the four path owners. [b's booking](https://ldc.floatingpragma.ai/observer-records.html?offset=1597151106) was with 1597151107, outside the path. Its exposure counts were 97 and 181 in units of π/6 and its two click pairs were (0,0) and (1,0). Observer 0 and j had no single stock. k lost its reservation.

The [native detector](../../../../coupled/coupled_run.cpp#L225-L245) samples the [spatial port-zero hand](../../../../CLOCKS.md#which-clock-the-candidate-inherited) at two booked exposures. Four binary outcomes at b cannot supply a phase history of a,b. Neither cut records the new colour preparation or an autonomous exposure per committed record. A test of the physical lapse would need a separately calibrated standard spanning the same identified events, with its duty independent of the setting.

## Replay from the RER root

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/beat
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.beat.measure | diff - "$d/record.json"
python3 -B -m pytest -q -W error -p no:cacheprovider "$d"
~~~

The [optional acquisition](archive.mjs) uses Node 22+, the sibling Collider checkout and both mounted Level 202 cuts. It checks both run manifests against the parent receipt. The catalogue verifies the larger cut's blocks and arrival directory. On the smaller cut the replay checks the four addresses, reporting masks and exact equality of all 48 material bytes and eight electric bytes per owner. The two cuts overlap and count once.

~~~sh
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
node "$d/archive.mjs" ../large-defect-collider "$archive" | diff - "$d/archive.json"
~~~
