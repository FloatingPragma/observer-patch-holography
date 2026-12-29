# A separately surveyed range along the eighteen-contact flight

The moving unit took a shortest contact path to 3432. **Over its first three contacts, its measured range to 3432 increased on a ruler made from return payments.** The range was 1.33122 at launch and 1.36407 at the third contact, in survey units. This ruler provides an independent length for each arm of the timed experiment. Its readings also show why interpreting it as an ordinary spatial ruler would change the inferred motion. [Both clocks and the two paths](../README.md) · [Earlier reciprocal work ruler](../../../../../../../../transverse_survey/reciprocal_beams/boundary_range/free_return/triangle_clock/resistance/README.md)

### 2a, 2b · What the 44 stations actually measured

Use copies of the early-pilot experiment at the paid gate, with the original unit at 1340, the funded pilot at 1582, its guide in place and 3432 vacant. Give each of the 44 stations on the two paths 512 additional units in turn. Every working station can issue freely. Compare each station’s debits through clearance to its debits on the pilot-and-original blank. Every funded trial produced 513 terminal debits against one on the blank. Both ends of every working contact incident on the 44 enrolled stations agree on their paid words. Four held sources were also funded after the blank had cleared. Their additional counts at every enrolled station were identical. [Books](books.json.gz) · [Native survey](acquire.py)

Write $H_{ij}$ for station $i$’s additional issue count divided by $3N$ when station $j$ receives $N$ extra grants. The reciprocal work survey defines its squared range by $D_{ij}=H_{ii}+H_{jj}-H_{ij}-H_{ji}$. This gives the following readings to the same destination, 3432.

| Place on the original flight | Station | Squared range |
|---|---:|---:|
| Launch | 1582 | 1361/768 |
| First contact | 1711 | 2767/1536 |
| Second contact | 1840 | 2839/1536 |
| Third contact | 1979 | 1429/768 |

The two cross responses both grew from launch to contact three. The home response grew still more. The three contributions to the squared-range change were +313, −88 and −89, in units of 1/1536. This explains why an excitation approaching by shortest contacts can initially recede on this instrument.

Sum the square roots of the measured squared ranges along each path. At contact resolution the original covers **14.67657** survey units and the earlier pilot **21.16877**. Because the pilot departed before the original and arrived later, the ratio of the original’s resolved mean speed to the pilot’s is **strictly greater than 0.6933126** on any common dating strictly increasing on the paired records. Equal speeds would predict a duration ratio of about 0.693313. The clocks establish the strict nesting, leaving the numerical duration ratio open. The speed bound concerns these summed lengths and permits equal or unequal speeds. [Exact rational bounds and clock replay](read.py)

The five landmarks enrolled before the survey have four positive Gram pivots. Using all 44 gives 43 positive pivots in exact arithmetic. If these observed ranges are read as straight Euclidean chords between stationary points, their minimum embedding dimension is 43. This excludes that particular three-dimensional chord interpretation. It leaves curved distances and other operational rulers open.

### A held prediction for changed hands

On the symmetric grounded contact graph let $L$ be three times the identity minus the working adjacency matrix and let $G=L^{-1}$. Over a complete three-door turn each station pays all three neighbours once. The remaining zero, one or two choices give a bounded discrepancy independent of the dose. At large dose $H$ approaches $G$ on occupied copies. A common stock offset at opening or clearance cancels in the distance differences when the columns have matching terminal holdings.

For the change $D_{c d}-D_{a d}$ take $a=1582$, $c=1979$ and $d=3432$. The three donor columns are paired with the dipole potentials $G(e_c-e_d)$, $G(e_d-e_a)$ and $G(e_a-e_c)$, respectively for donors $c,a,d$. In each column, reciprocity moves the imbalance onto the three payees' potentials at every station. Its contribution has absolute value at most the largest deviation of one payee potential from their mean, including the negative of an omitted door for a two-door remainder. Sum these bounds over sites and columns. Integer residuals and a positive barrier enclose every potential.

The limiting squared-range increase is **0.08973185–0.08973230**, with at most **60.851** payments of error in the numerator at dose $N$. Thus **679 grants suffice** to force an increase on the occupied chart for any initial hands. On the independent stock-one seed 1487, the three calibration sources gave an actual increase of **179/2037** at that dose. This forecast concerns launch to contact three. The individual intervening values above were measured on seed 1480. [Certificate](calibration.py) · [Held records](held.json.gz)

Run `python3 -IBS read.py` for the records and both timing gates. In the reference environment run `python -IB calibration.py` for the validated graph bounds, and `python -IB acquire.py` and `python -IB held.py` to reacquire the two surveys.
