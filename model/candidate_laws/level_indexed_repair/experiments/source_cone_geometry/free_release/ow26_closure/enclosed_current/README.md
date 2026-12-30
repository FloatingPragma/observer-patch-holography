# How much work crossed each boundary?

On complete Levels 2 and 3 and the bounded Level 202 opening, observer 0 funds one pulse. The four cuts enclose stations fewer than 2, 3, 4 or 5 contacts away. Count each paid contact once in its own direction by pairing issues with receipts. The registered depths and funding are supplied. Each observer's receipts order its local history. The measurement compares totals after clearance and uses no elapsed-time convention. [Plan](PLAN.md) · [Work ruler](RULER.md)

| Cut depth | Contacts crossing | Outward | Inward | Net | Inverse-square prediction using work prices |
|---|---:|---:|---:|---:|---:|
| 2 | 6 | 256 | 160 | 96 | 96 by calibration |
| 3 | 12 | 321 | 225 | 96 | 166.01 |
| 4 | 18 | 307 | 211 | 96 | 222.93 |
| 5 | 27 | 296 | 200 | 96 | 315.11 |

This table uses Level 202, door seed 1477 and 96 grants. All stations through depth five start filled. Outside stations can catch payments. In any region, adding the local receipts less issues cancels every internal payment. Thus net outward work equals grants admitted inside less the increase of work retained inside. A filled station stays filled at clearance. Moving the grant to a neighbour inside every cut or changing the initial doors preserves all four net totals. A quiet occupied source emits nothing.

**An independent storage measurement.** Choose one candidate store at each of depths 2, 3 and 4. The three differences between successive net currents predict which jobs cost two grants before launch and one after it. We verified those bids on independent copies in **48 of 48** preparations, covering all eight occupancy patterns, both door seeds and three levels. All three locations are filled after the first pulse. A further 24 grants on the same settlement give zero differences. Equal total deficits at different depths are distinguishable. The experiment identifies a deficit within each layer because there is just one candidate per layer. [Prediction](STORES.md) · [Two pulses and local bids](stores.json.gz)

**Which distance would give inverse-square dilution?** Assume equal effective normal area per contact. Constant net work then requires squared ranges proportional to contact counts on round equipotential cuts. The required ratio between the last and first squared radii is 27/6, while counting contacts along the radius gives 25/4. For the independent work ruler, place each detector at the receiving endpoint of its outward edge. If its reading were a common positive coefficient divided by its squared work range, the total would be proportional to the sum of inverse squared ranges. Fix that coefficient on the first cut. All 36 other totals across the six panels and two doses exceed the observed values. A change of length unit cancels from this test.

This is a measured conservation law for emitted and captured work. The calibrated flux still needs a connection to the stress and free motion of a persistent source before it can give Newton's strength. [Two balance implication](../../BALANCES.md) · [Directional response on a separate Level 202 optical preparation](../../../../particle_identification/photon/three_flights/pilot/radar/source/retained/regional_work/README.md)

Run `python3 -IBS read.py` for the independent ticket and range checks. Native replays use `python -IB acquire.py` and `python -IB stores.py`. [Original surveys](books.json.gz)
