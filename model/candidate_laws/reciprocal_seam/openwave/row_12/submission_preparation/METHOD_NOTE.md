# M10.5 proposed · Method for the row 12 enclosing comparison

**Scope**: A retrospective simulation on the electric-seam candidate at Level 202. The localized dual-electric winding is established on a prepared antisymmetric pair, with an electrically compensating neighbour and a booked delivery. The scientific conclusion concerns this preparation, the calibrated spatial perimeters and the signed material response. The row's model-selected localized configuration remains open. [Official criterion](https://github.com/openwave-labs/openwave/blob/f08908e375eae6a8cf11414a4c535c69c62a7cd1/MODELS.md#simplest-test-per-criterion)

## Construction and cuts

The original geometry comes from a strict **weak** repair on the archived chart. The owner is 1,431,127,786 and its neighbour is 1,431,127,797. The stored chart fixes their common gateway, orientations and neighbouring polygons. Every owner on a tested perimeter has all three physical gateways in the compact chart. The coloured stock, balanced starting flux and booked movements are fresh experimental preparations. The earlier held-pair assay pins the address and eligible interior ports. It had no enclosing electric measurement. [Archived perimeter geometry](https://github.com/FloatingPragma/observer-patch-holography/blob/161baf823dbdb809627b254cf5c2020964460dc2/model/candidate_laws/reciprocal_seam/openwave/row_12/source-contours.json) · [Held-pair apparatus](https://github.com/FloatingPragma/observer-patch-holography/blob/161baf823dbdb809627b254cf5c2020964460dc2/model/candidate_laws/reciprocal_seam/particles/standard_model/quark_channels.py#L25)

In units of $e/3$, the seven stock readings for vacuum, three colours, upper weak, lower weak and the double are $(0,1,1,1,0,-3,-3)$. At the neighbour, ports 41 and 43 carry the two orderings of red and green with amplitudes $+1/\sqrt2$ and $-1/\sqrt2$. Port 47 carries blue and 36 carries the lower weak component. A flux of one third from each colour port toward 36 balances all occupied ports. Every tested enclosure initially reads zero edge by edge. The twelve-port numbering and the full graph are supplied with the calibration. [Charge calibration and port chart](data/calibration-and-chart.json)

The two itineraries are $41\to40\to39\to0\to1$ and $43\to42\to39\to0\to5\to4\to3$. Each operation is a native full exchange with a vacancy. The term has amplitude one and writes the actual transferred charge. Both colour orderings give the same entire field history, so the signed pair remains coherent on delivery. The reference owner retains a blue stock of $+e/3$ and a lower weak stock of $-e$. The joint electric charge is zero. [Exchange function](https://github.com/FloatingPragma/observer-patch-holography/blob/161baf823dbdb809627b254cf5c2020964460dc2/model/candidate_laws/reciprocal_seam/electric.py#L30) · [Native replay](source/electric_endpoint.py)

## Finite implication and its measured premises

| Premise or conclusion | Attachment on this run | Formal source |
| --- | --- | --- |
| A balanced preparation and the same current in both records | Check outward divergence against the calibrated stocks before separation and after each exchange. The signed address pair reads $E_{ab}=-E_{ba}$. | [Native field and exchange](https://github.com/FloatingPragma/observer-patch-holography/blob/161baf823dbdb809627b254cf5c2020964460dc2/model/candidate_laws/reciprocal_seam/electric.py#L68) |
| Balance persists through charge transfers and face circulation | $D$ sums outward at each port. For a face boundary $C$, $DC=0$ because each traversed port is entered and left. The native source-cell test uses all 20 triangular internal faces at its declared step $h=1/3$. | [`preserves_budget`](https://github.com/FloatingPragma/observer-patch-holography/blob/161baf823dbdb809627b254cf5c2020964460dc2/model/candidate_laws/reciprocal_seam/openwave/row_01/seam_field/SeamField.lean#L8) |
| Region charge equals signed perimeter turn | Sum the local balances in the region. Each internal seam appears with opposite signs and cancels. Divide by $e$ to obtain turns. The perimeter character is the exponential of this signed sum. | [`enclosing_turn` and `map_rim`](source/StringEndpoint.lean#L26) |
| Neutral deformations and a spatial connection | Coarsen to owner regions. Only the source and the reference have nonzero charge modulo $e$. A component with no nonzero seam leaving it would have zero perimeter, contradicting its enclosed fractional turn. | [`isolated_endpoint` and `endpoints_connected`](source/StringEndpoint.lean#L53) |
| Independent colour check fixes the fractional class | Two colour levels contribute two thirds. A lower weak level shifts the signed charge by a whole unit. The commanded traceless colour turn fixes charge modulo one, while the signed electric reading chooses the lift. | [`charge_class` and `two_colour_lifts`](https://github.com/FloatingPragma/observer-patch-holography/blob/161baf823dbdb809627b254cf5c2020964460dc2/model/candidate_laws/reciprocal_seam/openwave/row_12/ColourTurn.lean#L11) |

On each perimeter the reader follows the polygon on the right of a gateway to the polygon on its left. It verifies that the ordered crossings form one closed cycle. For each crossing it compares both calibrated pointer outcomes. The source cycle crosses $8\to34$, $2\to13$ and $0\to39$ in order. The outward readings are $0,0,2$ in charge thirds. The signed lift sums to $2/3$ turns, and the product of the three factors $\exp(2\pi i E_{ab}/e)$ has quadratures $(-1/2,-\sqrt3/2)$. A turn of $-1/3$ has the same character. The signed pointer fixes which branch was realized. The phase is a reconstruction from perimeter readings. The independent phase apparatus applies a colour rotation to the delivered matter. [Ordered crossings, raw readings and reader types](data/electric-endpoint.json) · [Digital seam-pointer calibration](https://github.com/FloatingPragma/observer-patch-holography/blob/161baf823dbdb809627b254cf5c2020964460dc2/model/candidate_laws/reciprocal_seam/openwave/row_01/closed_cut/native.py#L19)

## Material detector and precision

The signed fixture has twelve separately calibrated material exposures. Let $w_p$ be the deposited electric weights, $k_p$ the positive clicks at port setting $p$, $N=262144$ the shots per setting and $\theta=\pi/6$. The detector samples one of the two occupied sites uniformly on each replica. Its normalized pair charge estimator is

$$
\widehat{Q/e}=\frac{2}{\sin\theta}\sum_p w_p(2k_p/N-1).
$$

For the documented family size 196 and $\alpha=0.01$, put $b=\sqrt{2\log(2\cdot196/\alpha)/N}$. The simultaneous signed-charge radius is $2b\sqrt{\sum_p w_p^2}/\sin\theta$. Each independent colour quadrature is $2k/N-1$, with radius $b+2\epsilon$, where $\epsilon=0.000035780753$ bounds the compiled single-stock rotation error. The bounds describe the registered conditional detector draws with their stated family allocation. The seam readings and reciprocal comparisons here are exact in the simulated pointer's resolved range. After the circulating-field step the two inner graph cuts use the finer rational field register. All five closed owner perimeters remain on the digital pointer's lattice. [Detector code](https://github.com/FloatingPragma/observer-patch-holography/blob/161baf823dbdb809627b254cf5c2020964460dc2/model/candidate_laws/reciprocal_seam/particles/standard_model/quark_channels.py#L60) · [Packaged weights, generators and count records](data/calibration-and-chart.json)

| Preparation | $Q/e$ and 99% radius | Colour-centre $(X,Y)$ | Odd-exchange clicks / shots | Colour Casimir |
| --- | ---: | --- | ---: | ---: |
| Fresh delivered antisymmetric | $+0.67715\pm0.02075$ | $(−0.49960,−0.86652)$ | 262144 / 262144 | $4/3$ |
| Fresh delivered symmetric control | $+0.66991\pm0.02075$ | $(−0.50103,−0.86514)$ | 0 / 262144 | $10/3$ |
| Earlier held antisymmetric assay | $+0.66453\pm0.02075$ | $(−0.49963,−0.86548)$ | 262144 / 262144 | $4/3$ |

The delivered relative sign determines the response of the odd-exchange projector $(I-S)/2$. For two colours the Casimir is $7/3+\langle S\rangle$. The symmetric control has identical charge-pointer probabilities and identical seam histories. Only the material exchange test resolves the relevant representation. Selecting either charge or centre alone would admit the symmetric competitor. The endpoint comparison establishes a winding on the prepared electric connection. The electric instrument can also resolve ordinary electric dressing with the same seam readings. Selecting a localized quark-string configuration independently of the prepared pair and schedule is the outstanding static row premise. [Same-route control](data/electric-endpoint.json) · [Official M10 standing](https://github.com/openwave-labs/openwave/blob/f08908e375eae6a8cf11414a4c535c69c62a7cd1/MODELS.md#oph-m10)

## Reproduction

The offline reviewer route uses Python 3.10 or later and only the standard library. Run `python3 -I -S -B headline.py` and `python3 -I -S -B headline.py --self-test` from the packet directory. It reconstructs the graph, both fields, closed crossings, meter calibration, count estimates and controls from the packaged records. Both checks terminate with status zero on the deposited files. Digest, numerical or structural disagreement exits with an error. Runtime here was under one second per command. The source-level run used Python 3.12.6, NumPy 2.3.5, SciPy 1.18.1 and SymPy 1.14.0. [Offline checker](headline.py) · [Authenticated files](SHA256SUMS)

To rerun the native acquisition in a fresh checkout of the proposed law at `161baf823dbdb809627b254cf5c2020964460dc2`, set `packet` to the absolute path of this `submission_preparation` directory. Run the following from that checkout. The two copies add the new assay and its recorded output. The carrier, field and material detector come from the named revision. Its collider reader also expects a sibling station chart. The packet includes the original compressed chart. Its uncompressed SHA-256 is `5b2dd1d617b3b8d2d4d9a3ac8e63960f9452390faf55b7cd200ec60a483b3413`, as bound in the calibration data. We replayed successfully from an isolated set of the revision's original dependencies with those three attachments. [Archived collider chart](source/compact-cells.json.gz) Use the project environment for Python. [Native assay](source/electric_endpoint.py) · [Law revision](https://github.com/FloatingPragma/observer-patch-holography/tree/161baf823dbdb809627b254cf5c2020964460dc2)

~~~sh
row=model/candidate_laws/reciprocal_seam/openwave/row_12
chart=../large-defect-collider/docs/LSS/data/compact-cells.json
mkdir -p ../large-defect-collider/docs/LSS/data
if [ ! -f "$chart" ]; then gzip -dc "$packet/source/compact-cells.json.gz" > "$chart"; fi
printf '%s  %s\n' 5b2dd1d617b3b8d2d4d9a3ac8e63960f9452390faf55b7cd200ec60a483b3413 "$chart" | LC_ALL=C shasum -a 256 -c - || exit 1
cp "$packet/source/electric_endpoint.py" "$row/electric_endpoint.py"
cp "$packet/data/electric-endpoint.json" "$row/electric-endpoint.json"
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_12.electric_endpoint --verify
~~~

From that checkout's `Lean` directory, use its pinned Lean 4.29.1 and Mathlib environment.

~~~sh
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_01/seam_field/SeamField.lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_12/ColourTurn.lean
lake env lean -DwarningAsError=true "$packet/source/StringEndpoint.lean"
~~~
