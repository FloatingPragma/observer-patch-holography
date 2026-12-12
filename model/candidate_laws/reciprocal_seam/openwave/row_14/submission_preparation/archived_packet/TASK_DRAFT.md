# Draft task: OW-14 signed charge profile of the neutral three-tag candidate (gate G1)

**Unfiled draft, on HOLD with the package.** This is no upstream task identifier, no prospective registration and no authorization to send. Every result below is already known. A run under this draft is a reproduction, and its gates check that the package reproduces itself.

## Requested comparison

At registered home 48006002 prepare the neutral three-tag colour singlet of the row 13 records: colour pairs on local ports (0,1), (5,9), (7,10) in the determinant colour singlet, lower weak stocks on ports 11 and 4. Open the chamber with a balanced spanning-tree field. Book the 58 registered full exchanges to receiving owner 48006004. At both stations read the one-port closed cuts, the range survey of the twelve-port cell, the load and contact-energy centres, the shell charges, the expected inner charge for weights x^r and the signed second moment. Read the same quantities on the 28 placements of the two lower weak stocks on the same ports.

Candidate, inputs and readers are those of [DESIGN.md](DESIGN.md) and [METHOD_NOTE.md](METHOD_NOTE.md).

## Gates

| Gate | Pass condition | Rejection |
| --- | --- | --- |
| G-a source identity | The four data files match [MANIFEST.sha256](MANIFEST.sha256); the two row 13 receipts name the chamber receipt by its SHA-256 | Any mismatch, read as an integrity failure |
| G-b chamber | 92 seams: three cells of 30 seams with one pattern and 2 gateways; largest port range 3 | Any other count or range |
| G-c preparation | Eight occupied ports 0, 1, 4, 5, 7, 9, 10, 11; tag charges +2, −1, −1 thirds of e; total 0 | Any other placement or charge |
| G-d centres | Load centres 0 and 5; contact centre 6 at both stations | Any other centre |
| G-e shells | Load mean shells 1, −1, 0, 0 and contact mean shells 0, 2, −3, 1 thirds of e at both stations | Any other shell |
| G-f inner charge | $1 - x$ and $x(1-x)(2-x)$, positive on 0 < x < 1 | Zero or negative value at some x in (0,1) |
| G-g moment | −1/3 e times squared port range on both rules at both stations | Any other value |
| G-h transfer | 58 bookings (11, 36, 11) on chamber seams; occupied-vacant counts and 23 nonzero net seam currents equal the receipt; receiver cuts equal the source tag charges | Any mismatch |
| G-i control | 14 negative and 14 positive moments over the 28 placements | Any other count |
| G-j negative controls | Moving the lower weak stocks to ports 0 and 1, and dropping the last booking, are both rejected | Either accepted |

## Inputs

The four receipts in [data/](data/) and the declared charge dictionary. No random seeds; all arithmetic is exact. There is no development or held-out split.

## Controls to add before a confirmatory run

A changed-law control on the same preparation and readers (a label exchange without a current write; a changed contrast coupling in the contact meter), the profile about every port of the cell, and a centre and tie rule written before the preparation is in view. [CONTROLS.md](CONTROLS.md) names them.

## Prior knowledge

Every gate value was published on 6 December 2026 in commit `4d3108988` and is recomputed by [headline.py](headline.py). The preparation and the transfer schedule were fixed on 4 December 2026 for row 13. The published row 14 test was public throughout. Nothing here is registered or pushed as a registration.
