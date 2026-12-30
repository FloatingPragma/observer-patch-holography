# A measured boundary current predicts an exterior triangle

On the long Level 202 optical guide, observers independently buy one job at each of two potential stores, 1603 and 189. The job costs two grants if that store is empty and one if occupied. Observer 160 and neighbours 167, 164 and 162 buy a separate work survey. The **directional payments crossing the source region predict all six squared work ranges and all four triangle areas** on both collars, at four doses and for each of four measured source holdings. Predicting the exterior triangle uses only the region's outward payments and the previously prepared exterior. [Registration and frozen predictions](PLAN.md) · [Original gravity and collision controls](../README.md)

### The preparation and the measurement

Use the original sector-4 positive guide, at its settled opening before any measuring clock is added. The original price at 189 is one, so a second grant placed there leaves and reaches 1603. To make two independently retained stores, withdraw the resident at 189 to the collector on every arm and then fill the selected sites. Restoring 189 alone reproduces the original working stocks and doors. Each filled store accepts its grant without issuing a payment. The alternatives have 0, 1, 1 and 2 retained units, read separately by the two local price probes. These are designed preparations of the normal repair law.

For each landmark and dose, first buy the survey on a vacant copy and let it settle. Then place the source deposits and read the extra payments across the boundary of the connected region {1603, 164, 189}. Freeze this record before acquiring the comparison in the opposite order, with the stores already occupied at the start of the survey. The predicted counts follow from ordinary abelian settling. On each working register the ordered list of possible payments is fixed by its initial cyclic door. Stabilizing two additions in either order yields identical cumulative per-door debits on a finite component with absorbing outlets. This compares payment totals. The two sequences have different local event times.

The three observers outside the region are 160, 167 and 162. In another native copy retain the vacant survey's settled exterior, hold all three source-region homes from spending and deliver to each exterior neighbour exactly the number of outward payments it received in the source-last assay. Outside observers can still pay into the region. Their measured per-door debits reproduce those in the localized source response throughout the enrolled exterior. To see why, restrict the original legal payment sequence to its exterior payments, moving the counted boundary credits to the front. The same exterior list remains legal, has the same settled exterior end, and the abelian property fixes its totals. Observer 164 reads its own count inside for the fourth landmark. The squared work range for buyers i and j is (Dii + Djj − Dij − Dji)/(3N), where Dij is the debit count at j after i spends N. Triangle areas and tetrahedral volume follow from the Gram matrices of those six readings.

### What the normalization buys

Across all 128 buyer experiments the outward payments **minus inward payments** equal the independently priced source count exactly. One trial has 13 outward and 11 inward payments for two stored units. This normalizes net work at that cut in native units. The direction of the gross outward payments carries additional information. Sending the same total to a single actual exterior neighbour, 167, misses 127 of 144 nonvacant squared ranges and gives the wrong area for the wholly exterior triangle on **all 24** nonvacant collar/dose/holding comparisons. Simply adding the two isolated one-unit range changes misses 36 of 48 squared ranges for the jointly occupied source. [Measured boundary response](source-last.json.gz) · [Held comparison](source-first.json.gz) · [Independent exterior drive and control](rim.json.gz)

| Dose and collar | Total work area, empty | Only 1603 | Only 189 | Both |
|---|---:|---:|---:|---:|
| 24, either collar | 1.397002 | 1.351945 | 1.377483 | 1.357876 |
| 96, collar 2 | 1.377409 | 1.380193 | 1.380208 | 1.379457 |
| 96, collar 3 | 1.387142 | 1.380798 | 1.387741 | 1.380792 |

The table was calculated on source-last copies before collecting source-first books. At 24 grants the first source decreases measured area on both collars. At 96 it increases measured area on collar 2 and decreases it on collar 3. The measured boundary profile is conditioned on the chosen buyer and its dose. These are work-ruler measurements on copies of the optical opening; the grants actively alter the source and its surroundings. The tagged optical time and pre-contact free motion in the parent experiment use separate, undisturbed copies.

### Which entropy could balance this area?

Vary the four preparation probabilities around the equally weighted reference. Hold their sum, mean retained count and mean measured tetrahedral volume fixed. If the four volumes in table order are V₀ through V₃, an exact two-sided tangent is proportional to (V₁−V₂, 2V₂−V₀−V₃, V₀+V₃−2V₁, V₁−V₂). Choose its sign so q₀ is positive and set max|qᵢ|=1. The reader bounds every area and volume square root with rational endpoints and proves the mean-area slope is nonzero on all eight dose/collar cases.

The Shannon entropy of the **two separate job bids** has zero slope at that reference, since the distribution on the four identified outcomes is uniform. Consequently no positive area gain balances this entropy tangent. The Shannon entropy of the **total** count has slope 2q₀ ln 2. At 96 grants on collar 3 this gives +1.20689 nats while the measured mean area increases by +0.000371408 per unit tangent. Both contributions in dS + η dA are positive for every positive η. The source labels alone therefore cannot select the regional entropy or its physical measure. This excludes these particular priors, readouts and work geometries as a positive-gain equilibrium together. The prepared ensemble need not be an entropy equilibrium.

The finite [stationarity theorem](../../../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean) requires regional entropy, a reference at equilibrium, physical area and fixed proper volume on the same variations. The [source budget](../../../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceWeighing.lean) requires an energy normalization and bounds on transmitted momentum, supports and other stores. The net current here is a measured source of spendable work. The exterior prediction establishes neither a mechanical stress per proper area and time nor the unfitted gravity seen in motion and light. OW-19 and OW-26 retain their standing.

### Reproduction

Run the reader with the Python standard library. In the reference-law environment replay both acquisition orders and the independent exterior drive.

```sh
python3 -IBS read.py
python -IB acquire.py source-last
python -IB acquire.py source-first
python -IB acquire.py rim
```
