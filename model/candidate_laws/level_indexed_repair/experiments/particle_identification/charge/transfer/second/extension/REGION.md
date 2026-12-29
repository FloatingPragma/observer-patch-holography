# Two contacts suffice to recover the full signed change

On six prepared Level 202 guides of level-indexed repair v0.1, the [count bound](MEETING.md#how-far-does-the-detector-have-to-reach) leaves exactly one possible receiving station D on each guide. Eleven payments after W, D actually receives the work. Two stations within two contacts of D hold the entire signed change. **The same local journals also occur for a neutral launch.** An outside measurement distinguishes these preparations.

## 1 · What the preparation supplies

The [plan](REGION_PLAN.md) specifies the residents, directions and four launch conditions. The search for a route used the old records. This experiment tests whether that design works under ordinary service. The new apparatus adds five residents before launch. The two receiving priorities reproduce the original payment entries through W’s first receipt for the corresponding launch. From then on the full preparation pays along

    W → B → Y → A → C → E → W → J → W → E → K → D → F

No additional grants enter. The radius counts working contacts. Its minimum of two applies to regions centred on the arriving payment that exclude W and retain the paid prefix. It gives no physical length.

## 2a · What the stations read

D receives from K on its own first credit. At this cut D can pay F immediately and D's signed change is zero. Compare each station with its own opening. J and K each read the opposite of the original sign. Their sum restores that sign since \(-2s=s\) modulo three. Every other change is zero. The [reader](read_region.py) uses the calibrated value of each matched payment, checking the result against prices on disposable copies where available. Some K stations have a collecting door, so the three-price measurement there is unavailable.

| Guide | Sign at W | W | D | J | K | Stations within two contacts of D |
|---|---:|---:|---:|---:|---:|---:|
| 0 | +1 | 33360908 | 32674321 | 32674323 | 33360904 | 10 |
| 1 | −1 | 32676930 | 32676957 | 32676953 | 32676932 | 9 |
| 2 | −1 | 33360946 | 32674371 | 32674381 | 33360932 | 9 |
| 3 | +1 | 32674412 | 32674357 | 32674425 | 32674362 | 10 |
| 4 | −1 | 32670726 | 33358343 | 32670721 | 33358340 | 9 |
| 5 | +1 | 32676884 | 32676893 | 32676887 | 32676894 | 10 |

Removing D’s resident preserves the arrival and both signed changes. The task to F now costs one grant and the flight ends at D. Turning J toward the vacant X instead leaves D silent.

## 2b · Which comparisons distinguish the source?

Moving S’s grant to U preserves total funding and makes the initial reading neutral. Every station within two contacts of D sees exactly the same sequence of paying doors and incoming payers through clearance. The extra change at S lies outside that region. The cheapest task at S costs one grant in both cases. **The particular task from S to U costs three grants after the signed launch and one after the neutral launch.** Comparing that price with the regional records distinguishes this pair on all six guides under both priorities.

The comparison concerns the compact payment journals, with no imported source history. The detector establishes a regional reunion. The sign and work separate during travel. Ordinary electric charge, continuous particle identity, calibrated proper time, rest mass and the final law remain open.

## Reproduce the comparison

Run `python3 -IBS reunion.py` to derive the centres and check the [48 exposures](region.json.gz). Run `python3 -IB region.py` with NumPy and the [native engine](../run.py) to repeat the acquisition at collar widths four and seven. The two widths give identical decoded records.

The archived gzip file has SHA-256 `6172d638c27baee7bf91ed078293746b7702dc5c6702c24379b40443b16c0d2c`.
