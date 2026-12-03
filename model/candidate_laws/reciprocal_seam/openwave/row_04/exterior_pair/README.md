# Can two outside stations recognize a pair during ordinary service?

On the Level 4 sphere, stations 2184 and 2187 recorded a strict double–vacancy contact and formed a weak pair. Later, 2187 met the vacant station 2186, and 2184 met the vacant station 4676. On simulated copies, each vacant station can tap its own port while the ordinary write is staged. When both stations record a weak sign and both work seams return cleanly, the signs are opposite with probability one on each of three aligned axes. The chance of reaching that comparison is **1/16 per preparation**. Reading the same vacant stations immediately after each untouched service gives an outside-weak outcome at both with certainty. The calculated intermediate signs and return flags belong to the added meters. The original archive records the contacts, loads and booking depths. [Contact selection](contacts.py) · [Exact meter and controls](probe.py)

## Which preparations support the two probes?

The search includes every enrolled strict contact with both endpoints in the declared region. At each end take its earliest later ordinary 1,0 contact with a vacant receiver in the region. The two receivers must be distinct. Selection uses the shared sharp receipts before consulting any weak reading. In the example the formation has booking depth 2. The two probes act at depths 3 and 8 on the respective services. These depths order appointments and have no calibration in seconds.

| Domain | Stations | Enclosed formations | Formations with both probes |
| --- | ---: | ---: | ---: |
| Complete Level 1 | 80 | 3 | 0 |
| Complete Level 2 | 320 | 20 | 0 |
| Complete Level 3 | 1,280 | 61 | 0 |
| Complete Level 4 | 5,120 | 218 | 2 |
| Level 202 certified central radius-64 region | 6,241 | 249 | 6 |

The local operator calculation applies to each eligible contact sequence because the native write is common to them and gives the same exterior effects in either endpoint order. The simulated draws below sample this common law. The counts are not multiplied by eight. Both receipts give every eligible address. The Level 202 receipt uses native address offsets from its stated base. Boundaries are excluded by the certified readership and the requirement that all four stations lie in the selected region. [Four small spheres](small-contacts.json) · [Level 202 region](core-contacts.json)

## What the two stations can compare

Each probe has three local outcomes, minus, outside weak, and plus. A second flag tests recovery of the blank-input subspace under the native undo. An interrupted service with a failed return falls outside the subsequent clean material history. We keep every first failure with its sign or outside reading. Following a clean first return, we keep every second outcome with both possible flags. The first return leaves the original sharp loads in place on every clean branch. The second probe acts on the other member of the pair.

Let $W$ be the complete 49-column native write. For a probe outcome with projector $P_s$ on the initially vacant port, $K_s=W^\dagger P_s W$ is the clean-return amplitude on the chosen input sector. A single weak stock facing a vacancy occupies the receiver on one of two equally weighted orthogonal collar branches. Writing $p_-$ and $p_+$ for the two aligned weak projectors on that stock gives $K_-=p_-/2$, $K_+=p_+/2$ and $K_{\rm outside}=I/2$. The unconditional tap effect is $W^\dagger P_s W$, and the clean effect is $K_s^\dagger K_s$. Their difference is the measured failure effect. Thus the total clean effect is $I/2$. The sum of the two clean signed effects is $I/4$ at either station. Their product on different members yields $I/16$ for two clean signed results, independently of the pair preparation. These effects and their complements follow from direct contraction of the full write and all three calibrated local projectors in each orientation. [Source operator](../../../../../experiments/joined_seam/replay.py) · [Acquisition and contraction](probe.py)

| Preparation or timing | Opposite signs given two clean signed readings, X / Y / Z | Both clean and signed |
| --- | --- | ---: |
| Strictly formed pair, tapped during staging | 1 / 1 / 1 | 1/16 |
| One endpoint receives a weak Z phase flip at birth | 0 / 0 / 1 | 1/16 |
| Two independent copies of the local marginals | ½ / ½ / ½ | 1/16 |
| Both receivers read immediately after each untouched return | No signed coincidences | 0 |
| Changed quiet rule bypasses the write and undo | No signed coincidences | 0 |

All three staged preparations give a failed first return with probability ½, a clean first return followed by a failed second return with probability ¼, and two clean returns with at least one outside reading with probability 3/16. In 4,096 simulated copies per axis, the intact pair gave 268/268, 219/219 and 270/270 opposite clean signed coincidences on X, Y and Z. One equal sign in any of these accepted comparisons would contradict the ideal intact-pair prediction. The exact rates above come from the Born calculation. The seeded draws illustrate what the receivers' records can look like. [All outcomes, probabilities and illustrative counts](meter-laws.json)

The phase flip and the independent-stock control leave the original one-site weak marginals intact. The joint records of the two additional stations distinguish those preparations during contact. At an untouched service boundary the same receivers again have vacant stocks. In the [separate after-release experiment](../address_reference/README.md), exchange of complete stocks makes a source change visible to two outside stations after the services finish. Together these experiments locate when and how an exterior instrument can acquire the pair information. Attaching it to an effective particle, and explaining the selection of the quiet rule independently of a stability target, remain open. [Row 4 scientific review](../REVIEW.md)

## Replay

From the research repository root, use Python with its NumPy, SciPy and SymPy dependencies.

```sh
experiment=model.candidate_laws.reciprocal_seam.openwave.row_04.exterior_pair
python -B -m "$experiment.contacts" --verify
python -B -m "$experiment.probe" --verify
python -B -m "$experiment.contacts" --level202 /path/to/level202-r3000/material --verify
```

The first two replays use the release's checked-in small-sphere archives and source. The last replay additionally checks the hashes of `keys.u64`, `rows.u8`, `neighbors.u32` and `core-mask.u8` against the [Level 202 material manifest](../../../runs/level202-r3000/level202-central.json).
