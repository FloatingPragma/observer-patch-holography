# Can the measured work tetrahedron serve as a radar ruler?

**On six of eight Level 202 preparations, every completed marker round trip admits the six lengths purchased by the work survey. On the other two, changing how long L waits before replying to M rules out any single positive conversion from M's propagation duration to one fixed M–L length.** Both conclusions hold at 48 and 96 grants. Neither conversion factors nor distances in metres have been independently calibrated.

## What the four observers measured

Z, L, M and R are the four stations in the archived roster. The [work survey](../../sky_survey/README.md) buys six symmetric length readings when the third sky reply reaches M. These are separate copies with the same source preparation as the marker round trips. The six entries remain identical across all eight preparations and the three surveyed receive cuts (launches 2, 40 and 43) at each dose. The work survey did not buy a new length on each radar shot.

| Grants | ZL² | ZM² | ZR² | LM² | LR² | MR² | LMR face area² | ZLMR volume² |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 48 | 11/16 | 47/72 | 49/72 | 73/72 | 77/72 | 1 | 1025/5184 | 65137/8957952 |
| 96 | 197/288 | 95/144 | 11/16 | 1 | 155/144 | 143/144 | 451/2304 | 12569977/1719926784 |

The area column belongs to the outer station triangle LMR. M's three incoming port tips form a different triangle.

On each marker return, A is the caller's first marked issue, B the mirror's first marked reception, C the mirror's first reply issue and D the caller's first returning receipt. The tested reading is the whole two-way propagation duration on the caller's clock, including intermediate relays and excluding the mirror's actual wait:

    T = [t(B) − t(A)] + [t(D) − t(C)].

One caller's incoming work credits sit at consecutive integers. Every other event may fall between credits, in strict paid causal order. Within one preparation, a caller uses one dating of the common work history for all its marker controls. Independent callers may assign different dates to the same events. Each of the two work doses is tested separately.

## The comparison

Retain the four positive caller factors already used in the [radar range experiment](../README.md), in order Z, L, M, R: **1, 9/20, 9/10, 9/20** work-length units per whole two-way tick. The fixed-ruler hypothesis requires each caller's factor times T to equal the purchased length to the mirror. These factors are compatibility witnesses. No common clock or cross-station simultaneity is assumed.

- All four callers fit both purchased length tables on preparations 00/11 EE, 10/01 EE and all four LL controls. Each observer can use the same dates for every completed launch at gates 2 and 9, both marker modes and mirror delays zero and three.
- On 01/10 EE and 11/00 EE the measurements admit all three non-M callers and all M histories with a single delayed shot held out per preparation. At gate 9, M issues at its credit 11 and takes both returns at the *same* credit-16 receipt. L takes the two requests at the same credit-16 event. L issues its replies at two strictly ordered entries, 82 and 87. Increasing C strictly reduces T while A, B and D stay fixed. Any positive conversion gives different propagation lengths for these two trials. Either trial can only be interpreted in light of the instrumental definition of T, which includes travel through intermediate relays. This excludes the stationary work-as-radar interpretation across both controls. It does not identify gravity or the cause of the path change.

The full comparison includes 384 fresh marker returns and 184 complementary shutter returns. Dropping only the two specified delayed returns admits all remaining 566 across their respective preparations and callers. The incompatibility assumes that changing the marker neither changes the observer's underlying paid clock dates nor changes the claimed fixed distance. The replay checks that deleting the two marker bits gives the identical underlying paid work journals within each preparation. If the detector allows the inter-credit dating to vary with the marker, the same-event subtraction has no fixed timing target.

## Why the positive result is exact

The [replay](read.py) independently reads the archived work purchases at all 48 cuts and checks [256 rational witnesses](charts.json.gz). For each preparation and caller, the archive supplies one locally dated chart for each of eight corners of a box in that caller's three incident lengths. At every corner the verifier dates every event in the entire original unmarked graph in strict causal order and checks all included two-way durations together. Each table of actual lengths, including its irrational square roots, lies inside the box. Trilinear interpolation of the eight full charts then realizes its exact lengths. Convex averaging preserves both strict order and the exact linear timing equalities. All callers read the same unordered edge lengths, with their separately tested clocks.

**Radar resolution at the actual work volume.** Start with either measured tetrahedron. Scale both directions in the LMR plane by 401/400, and the perpendicular direction by (400/401)². This preserves the particular measured volume exactly while increasing LMR area by a factor of 160801/160000, about 0.501%. An edge of original squared length q has its new squared length between q(400/401)⁴ and q(401/400)². The verifier checks both bounds lie inside its certified length box for every purchased edge. The two different areas therefore admit the same marker records and caller factors wherever the original fixed ruler fits. The work purchases distinguish the two tetrahedra. The marker timings and a supplied work-volume constraint alone cannot distinguish their outer areas. This is a demonstrated ambiguity of at least that size, not a measured change or a limit on the largest possible change.

Run `python3 read.py` from this directory. The compact integer archive was found by maximizing strict separation of causally ordered events with a linear program. Verification uses rational arithmetic and the Python standard library. The result concerns the tested preparation, instrument and receive cuts. A common calibration for gravity still requires a physical comparison that selects the ruler and separates relay response from a change in the observers' range.

The two first-issue exceptions have a measured resolution. [Dating the signed ticket that delivers each detection](return_ticket/either_end/README.md) gives a compatible calibration on all 568 completed exchanges. A [separate stamp at Z](return_ticket/README.md) checks the intermediate relay directly.
