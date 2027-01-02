# Identical exterior records, different harmonic prediction

**2a and 2b · OW-26 and OW-27 · bounded Level 202.** Observer 1122 and its three neighbours receive exactly the same records in two experiments, even if they inspect every page carried by each arriving payment. Their mean spectral shift in the [harmonic proposal](HARMONIC.md) differs at first order. This is a constraint on deriving that prediction from these observers’ records. It establishes no measured spectral shift.

[Native books and pages](shield.json.gz) · [Independent replay](shield.py) · [Native acquisition](acquire_guard.py) · [Contact and door archive](radial.json.gz)

## Change the first three grants

Use the [quiet opening](RADIAL.md) with seed 1477, placement zero and stock one. Work in the component of 6,426 registers, and count from before the first purchase. Take $u=1338$ with neighbours $N=\{1225,1229,1457\}$.

* **A.** Give three units to $u$ and clear.
* **B.** Give one unit to each member of $N$ and clear.
* **Both.** Give 128 units to $u$ and clear again, keeping all previous records.

In A the first three issues visit all three neighbours and return the hand at $u$. In B the first lane has no work. The three neighbours then have identical funds on both copies. Initially none of these four workers carries a label, page or designated clock report. After that first visit all future issues in this experiment use the same doors and carry the same label masks. The initial difference stays at three extra issues at $u$ and one extra receipt at each neighbour in A. The first purchase in A has 5,298 issues. Already 779 observers outside these four have entries at that cut.

At both intake priorities and both traversal orders, **all 6,422 exterior registers retain identical histories**. The replay checks signed postings, labels, page updates and the two delivered clock marks after each receipt. The reports at readers 0 and 5, including direct contacts, offers and acknowledgements, agree. Here an issue or receipt is compared by directed contact and ordinal. The supplied funding decisions are private to the laboratory and their recipients.

## What a page can reveal

The [service](../../../service.c) sends retained pages, and a recipient copies only a missing page. Three different author dates survive the second purchase. Each neighbour in $N$ recorded its own first pair of labels 2 and 4 at one credit higher in A. No other retained page differs. At all seven possible recipients of those pages, $1116,1120,1334,1338,1342,1576,1580$, the slot already holds that recipient’s own original by the second clearance.

**A receiver inspecting an incoming page can tell more.** At 1116, receipt 283 from 1225 carries the author credit **346 versus 345**. Observer 1116 keeps its own original in both cases. The [journal](../../../engine.py) records the arriving mask and any new local original. It has no entry for a discarded duplicate page. The replay reconstructs the incoming contents separately. Exactly the six registers at distance two see a difference of this kind. At distances three and beyond even the incoming pages agree.

These bounds persist under matching ordinary grants after the second clearance. Stocks, hands and service phase agree. The three differing pages cannot be copied through the seven occupied slots. The masks in $N$ already contain two labels, so a later strict enlargement can never create a new pair there. Their extra receipt is absent from the two designated clock reports since none of them is reader 0 or 5. Induction on service therefore preserves the agreement. This includes adaptive probes choosing the same actions from the equal records, within the admitted budgets. It excludes access to the four private books, choices based on the six unequal incoming payloads and any extra apparatus that reports the private clock dates.

## A contrast beyond the differing messages

At the second cut, observers $1122,1019,1231,1037$ have respectively **225, 240, 239, 194** receipts on each copy. The last three are all the neighbours of the first. Write $\Delta$ for A minus B. For the full history let $H$ be issues divided by three and let $P$ be reciprocal adjacency divided by three, with zero value at collection. The [harmonic construction](HARMONIC.md#what-is-supplied-by-the-third-coordinate) gives

$$
 \Delta H=\delta_u,\qquad L=4(I-P),\qquad \Delta\Psi=\sqrt L\,\delta_u .
$$

A constant shift of all potentials would be invisible in a frequency comparison. Here the difference varies even on these four exterior books. At $i=1122$,

$$
 \Delta\Psi_i-\frac13\sum_{v\sim i}\Delta\Psi_v
 =2[(I-P)^{3/2}]_{iu}
 > 2\frac{3}{128}\frac{2}{3^4}=\frac1{864}.
$$

Indeed the finite walk reaches collection from every site, so $P$ has spectral radius below one. All binomial coefficients of $(1-z)^{3/2}$ from degree two on are positive. There are exactly two length-four walks from $u$ to $i$, none shorter and further walks by backtracking. The bound uses only the fourth term.

Under the proposed weak stationary spectral law $Z_{iv}=\eta(\Psi_i-\Psi_v)+O(\eta^2)$ with common coupling, the change in the mean of the three redshifts has linear coefficient above $1/864$. An instrument determined by the matched exterior records must instead give the same reading or the same conditional distribution. Equating both accounts throughout these preparations would therefore fail at first order. The physical interpretation, stationary exposures and instrument are hypotheses. This argument says nothing against computing $\Psi$ from **all** the books. Starting the count at the second purchase also removes the difference in $H$.

Run **python3 -IBS shield.py** for the archive replay and exact bound. Run **python -B acquire_guard.py** in the project environment to repeat the native trials and compare the archive.
