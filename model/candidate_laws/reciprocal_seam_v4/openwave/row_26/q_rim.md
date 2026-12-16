# When can the outer faces distinguish the four closures?

**2a · Through three free field records even the combined rim readings agree.**
At the fourth record one signed link separates all four outcomes.
[Exact check](test_q_rim.py) · [Patch](q_boundary.md) · [Launch](q_release.md)

Use the Level 202 r3000 DE panel, seed 2026120202, shot 0, release
`20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups. Stop the matter sharply after BC then
AB and CD. Hold all stocks, with no extra pulse. Start each holder's
count at the handoff and match continuing field records. Keep the word
private until the detector reports have been recorded. Use fresh copies
at each stop. The same test applies after the [larger preparations](q_tangents.md)
if the sharp closure is the only input carried forward.

The 46 boundary faces of the extract have 364 oriented rim links and
265 distinct holders. The holders remain vacant on all four outcomes.
Compare signed electric readings in thirds and the integrated magnetic
fluxes. Even including other links and magnetic faces incident on these
holders gives the same records through write 3. At write 4 the electric
answers differ on 62 rim links belonging to 32 boundary faces. Boundary
faces' own fluxes still agree.

| Face and directed receiver | Multiplier | AD | AC | BD | BC |
|---|---:|---:|---:|---:|---:|
| 50 · 1597174080 → 1597174083 | 26244 | 0 | −5 | 9 | 4 |
| 93 · 1597174404 → 1597174407 | 8748 | 0 | −7 | 7 | 0 |

Multiply the write-four answer **minus a matched AD reading** by the
listed factor. Reversing the receiver reverses the signs. The first
row resolves all four with absolute error below 1/26244 per signed
reading, including the AD calibration. The second row leaves AD and BC
indistinguishable. These are design tolerances on sharp trials.

## Why the missing neighbours do not supply a boundary condition

Relative to AD, only AB (+4 on BD and BC) and CD (−4 on AC and BC)
change at handoff. Magnetic differences vanish. The [linear update](face_balance.py)
on the contrasts, with z the integrated flux divided by three times
the face weight, is

    z′ᵢ = zᵢ − Σ_{d on i} E_d / (9 weightᵢ)
    E′_d = E_d + z′ᵢ − z′ⱼ,     j on the reverse dart.

At entry and before every update through the fourth, all affected links
have both faces in the chart and neither endpoint on the rim. The exact
test also checks that all incident flux contrasts vanish then. Thus the
next magnetic changes stay inside and the 148 darts to unlisted faces
carry zero differential signal through the fourth update. This induction
uses common exterior data and the same free law, without setting unknown
absolute readings to zero.

A fixed function of these early local histories must agree across words.
This includes shared processing of those histories with independent
randomness in distribution. The conclusion excludes extra source labels,
different prehistories, external messages or clocks carrying the choice.
It concerns the sharp field reports. Equal means alone would not give
the same conclusion for arbitrary fluctuating fields or invasive
measurements. Identifying a physical area scale with a function of just
these records is an additional premise.
