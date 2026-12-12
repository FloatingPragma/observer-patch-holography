# What two reports tell observer 0

The first report in observer 0's journal is its own home reading. At version 2 it records a double at native offset 1597151117. At version 3 it records a vacancy at 1597151114. The Large Defect Collider can look up the two observers' separate electric records. The first charge goes from −3 to 0 and the second from 0 to −3, in thirds of an electron charge magnitude. Both report the same transfer with opposite signs. At offsets 1597150810 and 1597150811 the same two loads become two singles with **no** charge transfer. These are the earliest fully heard examples of each outcome, with ties broken by the double's offset. The first-arrival versions order the reports on observer 0's journal. They do not date the transfers.

[Collider readback](ldc.json) · [All prefixes](receipt.json) · [Public run manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r7904/manifest.json) · [Level 202 catalogue](https://floatingpragma.ai/experiments/lss202-data.html)

## Check the same observations in the Collider

Open the [transfer](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044791453344) and the [quiet pair](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044791452431). The Collider lists both as single seams. Their primary electric energies are ½ and 0 in field units. The [energy calculation](https://github.com/muellerberndt/large-defect-collider/blob/a476e799ac920b0a10aa7e72e4a7ec3d2cfe8baf/docs/LSS/strict-link-energy.js) counts the seam once, giving (Δq/e)²/2 for zero incoming flux. This is the electric contribution at formation. It does not measure the rest mass or the energy of an emitted photon.

Run `python3 -B model/candidate_laws/reciprocal_seam/cosmology/public_pairs/catalogue.py` from the RER root with Python 3.11 or later. This [small check](catalogue.py) reads just the public catalogue index and one compressed SQLite file. It verifies both checksums, matches the two native addresses, slots, charges and primary fluxes for each pair to the [Collider readback](ldc.json), and reproduces the links and energies. The catalogue sorts the addresses numerically. The order of the transferring pair therefore reverses when compared with the load order used here. The catalogue and the raw bytes describe the same preparation.

## Which records are compared?

The public electric release is `20261203-electric-seams-v1`, run `level202-r7904`, seed 2026120202. The manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Observer 0 is row 82550383, offset 1597151118 relative to the base in `material/geometry.json`. The journal supplies a first load and a version for each of 91,149,110 origins. The separate sharp electric reading at shot 0 supplies each endpoint's charges before and after the primary comparison. Their join uses the same prepared addresses. Observer 0 did not acquire an electric time series. Booked swaps use a separate preparation and are excluded. The cut ends one version before the first halo arrival and has no seal.

The checker verifies both producer hashes, every input file against the manifest, every reported load and local balance, and both addresses, slots and signs of all 4,107,926 strict pairs in the buffered archive. A strict comparison converts a double and a vacancy into two singles. A site can participate in at most one. An abstention supplies no flux value. A completed quiet service supplies a measured zero. The electric producer assigns one shared binary outcome to a strict pair. Agreement tests the recorded consequence of that rule. It cannot identify an independent origin of the rule or distinguish a classical shared bit from an entangled preparation with the same sharp statistics.

| Last version | Heard origins | Both ends heard | Of those, charge moved | Just one end heard, charge moved | Net change | Load-weighted change |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1,976 | 5,684,613 | 244,179 | 122,163 | 129 | +51 | 733,365 |
| 3,952 | 22,768,107 | 975,937 | 487,847 | 245 | +3 | 2,927,817 |
| 7,904 | 91,149,110 | 3,908,152 | 1,951,846 | 515 | +81 | 11,712,621 |

The last two columns use units of `e/3`. These are nested selections from one preparation. The separate stock sum `Σ (nᵢ−1) Δqᵢ` over heard addresses equals six per fully heard transfer plus three per transfer with only one end heard. The net change counts only the signed excess on those partly heard transfers. The two identities hold at **every** prefix from 0 to 7,904. This extends the [complete small-sphere comparison](../cmb_record_bridge/README.md).

## A prediction for every weighting of these pairs

Write the two changes in units of `e` as X and Y, oriented from the prepared double to the vacancy. Their measured possibilities are (1,−1) and (0,0). For transfer fraction f the empirical covariance is −f(1−f). Multiplying the two measured one-end distributions would give zero covariance. Joining by address therefore carries information absent from either histogram.

In each complete pair the first reports arrive exactly one version apart. Give a report at version r the weight exp(iωr). Add the two weighted changes within each pair and **then sum the squared magnitudes across pairs**. Dividing by the sum of the separate endpoint squares gives exactly 1−cos(ω). This follows from opposite signs and the measured unit gap, including pairs with zero transfer. With constant weights the raw power vanishes. Alternating the sign by version gives 7,807,384 in units of e², twice the separate-end value of 3,903,692. The checker evaluates both directly from the endpoints. [Finite proof](../../../../../Lean/Screen/FiniteCmbBandpower.lean)

The frequency is in radians per journal version. The sum omits interference between distinct pairs. It is neither a spectrum in sky angle nor a measurement of the primordial scalar tilt. A separate [public sky comparison](../../../../../code/cosmology/public_sky/README.md) tests the conditional cosmological formulas in astronomical units.

## Replay

From the RER root with Python 3.11 or later, NumPy and Node 22 or later, use the [release layout](../../RUNS.md#local-data-and-collider). The first command streams the public files from a local copy of the observations directory. The second uses online byte ranges and the [Collider reader](https://github.com/muellerberndt/large-defect-collider/blob/736daf0e2fa632e872e5f5d8527545fa06176667/docs/LSS/electric-archive.js) to check four endpoints, including their reciprocal neighbours. Both commands read existing records.

```sh
p=model/candidate_laws/reciprocal_seam/cosmology/public_pairs
python3 -B "$p/compare.py" "$OBSERVATIONS" --verify
node "$p/ldc.mjs" ../large-defect-collider | diff - "$p/ldc.json"
(cd Lean && lake env lean Screen/FiniteCmbBandpower.lean)
```
