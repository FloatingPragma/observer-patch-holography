# How far from a moving receipt do observers have to look to recover its source reading?

At observer 8192’s receipt 2625, the surplus and the changed doors within one working contact give `(0,2)`. Including the observers two contacts away restores the donor’s `(1,0)`. On the rest of the first flight a two-contact neighbourhood loses that reading. The smallest fixed radius that works throughout is **48 working contacts**. On a separate flight reaching observer 39936 it is **192**, even for a single ternary coordinate chosen to favour transport. [Original detector and preparation](../README.md) · [Independent serial-flight archive](../../../photon/static_response/mass_support/ordinary/README.md)

### What the observers add (1, 2a)

Use the complete Level 5 stock-four, seed-87491, placement-one opening after clearance. In a matched continuation with no further grant, every working station retains its resident and records no payment. A single extra unit therefore identifies the journey one bilateral ticket at a time. On the serial runs each comparison begins immediately before the named grant with all previous grants cleared. Ticket order measures progress along a single journey. Each named receiver dates its own arrivals by its receipt count.

Use the [two grounded ternary coordinates](../meter.py) fixed before inspecting these flights. At each arrival at $v$, centre a fresh ball of working-contact radius $r$ on $v$. Include the surplus contribution $q_v$ and the change in ready-door reading at every member since this grant. Each payment $a\to b$ contributes $q_a-q_b$ at its payer. Thus an observer can read its door term by comparing its paid directions to its own pre-grant door. Add both coordinates modulo three. Every ball uses shortest paths in the full working contact graph, including unvisited sites. The radius counts register contacts and has no fitted length or time scale.

The reader also verifies selected sums at the boundary. For the ball centred on that particular receipt, start with the grant vector if its donor lies inside. An inward crossing adds its recipient’s $q_b$ and an outward crossing subtracts its recipient’s $q_b$. Interior payments cancel. Each crossing has a matched issue and receipt, so its exterior endpoint can report it. This is an accounting identity on the same transfers. The donor vector must still be supplied when its admission is enclosed. [Reader](read.py) · [Conservation theorem](../../CLASSIFICATION.md)

| Release | Working receipts before collection | Minimum fixed radius for both coordinates | Smallest fixed radius achievable by any scalar nonzero at admission |
|---|---:|---:|---:|
| Donor 0, `(1,0)` | 356 | 48 | 47 |
| Second positive donor 10, `(1,0)` | 322 | 39 | 39 |
| Opposite donor 4, `(2,0)` | 346 | 48 | 47 |
| Zero donor 2, `(0,0)` | 328 | 42 | No such scalar |
| Other lane, donor 1, `(0,1)` | 264 | 27 | 26 |
| Next serial grant 2 at 0 | 261 | 27 | 26 |
| Serial grant 42 at 0 | 1,746 | 119 | 118 |
| Serial grant 16,734 at 0 | 6,196 | 192 | 192 |
| Serial grant 298,355 at 0 | 2,613 | 129 | 129 |

We then froze radius 48 from the first flight and continued the ordinary native bank for **the immediately following grant at 0**. The frozen aperture matched all **261 of 261** working receipts. Every pair of visited registers lay within 48 contacts. The minimum radius for that new flight was 27. This chronological control shows how a large aperture can pass every check on a short flight and fail on a longer one. [Holdout plan](PLAN.md) · [Dated second-flight books](second.json.gz) · [Native acquisition](acquire.py)

Each number is an exact minimum over **all** integer radii on the specified journey, including admission and every working receipt. Even a bigger ball can change a correct reading. At observer 39936’s receipt 2417 on grant 16,734, the radius-three sum is `(1,0)` and the radius-four sum is `(2,2)`. Earlier on the same flight, at the 3,787th working payment to 37381, the radius-191 sum is `(2,2)`. Just observer 2051, 192 contacts away, has a nonzero door term outside, `(2,1)`. Their sum restores `(1,0)`. Grant 16,734 was retained in the earlier archive for reaching a distant receiver. The three serial flights test the same meter on other door histories. Their selection supplies no frequency estimate for arbitrary releases. [Serial selection and paid symbol controls](../../../photon/static_response/mass_support/ordinary/README.md#2b--can-the-same-flight-deliver-the-first-distinguishable-signal)

### Can observers identify the source by any other reading of the same books? (2a, 2b)

Observer 1574 receives the same payment on credit 2320 across the positive (0), opposite (4) and zero (2) releases. Pool every compact payment word recorded since their common opening by every observer within **41 working contacts** of 1574, up to this receipt. All three alternatives agree exactly, including directions, five-bit payloads and local issue and receipt counts. The result persists if each observer also knows its own admission, ready door and holding. At radius 42 there is a difference for each pair. Any reader of the specified radius-41 records has the same evidence for all three signs. The comparison includes the entire compact book prefix, including silence at workers that received nothing. It does not exercise an active probe or measure additional page and peer-clock reports outside that compact archive.

Observer 4097 is 45 contacts from 1574 and received no original grant. Its own paid directions through that same cut retain `(0,2)`, `(2,1)` and `(0,0)` for grants at 0, 4 and 2. Taking minus the odd coordinate distinguishes the three measured source readings. When another grant of the same positive class starts at 10, 1574 still records its payment but 4097 records none and gives zero. This exterior witness can read a trace of the preparation and fails the source-portability control. Separately, the marked-payload controls on serial grant 16,734 let 39936 distinguish `3c`, `7c` and `bc` at credit 2417 with the entire route held fixed. Thus its book can resolve a deliberately carried distinction.

The finite exclusion applies to the stated additive regional sum and, at one arrival, to any passive reader of the specified compact books. The conserved label can be stored across a trail of paid doors. A different dressed observable, a field response or a preparation-independent measurement of electric charge needs its own comparison. These data supply neither an electron unit nor a constituent charge. The [earlier two-endpoint test](../../../../moving_response/README.md) measured binary closing parities on a different Level 0 roster.

Run `python3 -IBS read.py` here. It reconstructs the paid routes and both ternary coordinates from the existing archives using the Python standard library. With the native NumPy/compiler environment, `python3 -IB acquire.py` independently regenerates the chronological second-flight evidence.
