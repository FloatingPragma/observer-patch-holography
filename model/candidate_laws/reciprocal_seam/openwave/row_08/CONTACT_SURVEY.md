# Which archived contacts leave a remote magnetic reading?

The native sharp electric sweep supplies the initial and settled charges, the material loads and the current on both sides of each strict contact. On four complete spheres the strict guard admits 302 contacts. All restore two single loads. On 161 of them the two endpoint charges also return to a common local reference. In the radius-24 Level 202 camera this happens at 20 of 37 contacts. The field clock and remote detectors below use matched preparations on the archived wiring. [Endpoint projection](contact-readings.json.gz) · [Detector results](contact-survey.json)

## Selection and endpoint consistency

Select every reciprocal strict service inside the declared domains using the material guard alone. Fix the two-single reference before reading the outcomes. Put the upper weak single at the former double and the lower weak single at the former vacancy. The separate charge differences of the two inputs are then $-e$ and $+e$. The native electric pass uses one draw per contact to write both settled charges and the signed current. Given the current into the former double, the verifier uses the repair law to recover both charges and checks the stored charges, loads and opposite pointer. A unit deposit restores both charges. Zero leaves both deviations on singly occupied stocks. The two collar possibilities on each branch together have probability $1/2$. Counts below are the original sharp shots. [Native electric pass](../../coupled/electric_run.cpp) · [Source columns and symmetry](NATIVE_CHANNEL.md)

| Preparation | Reporting owners in domain | Strict contacts | Both charges restored | Both deviations persist |
| --- | ---: | ---: | ---: | ---: |
| Complete Level 1 | 80 | 3 | 0 | 3 |
| Complete Level 2 | 320 | 20 | 12 | 8 |
| Complete Level 3 | 1,280 | 61 | 33 | 28 |
| Complete Level 4 | 5,120 | 218 | 116 | 102 |
| Level 202 radius-24 camera | 901 | 37 | 20 | 17 |

The acquisition verifies the four sphere manifests and the complete material, electric and adjacency objects used in each sphere. The Level 202 acquisition checks its manifest and takes the relevant byte ranges through the Collider camera. The two-ended list agrees with every strict service in the separately deposited aperture projection of the same sweep, including the zero-current cases. The Level 202 sites are offsets relative to the stored native address base. All five manifest SHA-256 values are in the receipt. The radius-7,904 manifest digest is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. [Archive reader](acquire_contacts.mjs) · [Enrolled camera](../row_04/phase-aperture.json) · [Collider camera revision used for acquisition](https://github.com/muellerberndt/large-defect-collider/blob/1fe8ebffd533269d62452c7ec92f0a6fc13eb150/docs/LSS/player-archive-camera.js)

## Where does the field energy go?

Open all 1,148 enrolled seams and 188 complete six-seam faces of the retained camera. Compare the source with its restored matter reference on the same graph. Set the initial *difference* field to the unique gradient satisfying the initial difference of Gauss readings and set the magnetic difference to zero. A common absolute background must obey its own Gauss constraints. On the clearing branch, write a unit current $j$ on the source seam. In units of $e$, the incoming difference field is minus the gradient component of $j$. On the zero-current branch the difference stays electrostatic. Subsequent matter operations are held or quiet on the prepared local singles and the free field evolves on the declared aperture.

Let $D$ be the vertex divergence and $C$ the face curl. The connected components supply seven redundant vertex equations. Removing one per component gives $D_0$. The rows of $C$ are independent and $D_0 C^T=0$. On a clearing copy the following are squared-field energies, normalized with the native factor $1/2$ at zero initial magnetic field.

| Field reading | Energy |
| --- | --- |
| Initial relative electrostatic field | $U_L=(D_0j)^T(D_0D_0^T)^{-1}(D_0j)/2$ |
| Outgoing wave on the measured faces | $U_R=(Cj)^T(CC^T)^{-1}(Cj)/2$ |
| Stationary circulation after the contact | $1/2-U_L-U_R$ |

The verifier solves both sets of integer systems for all 37 source seams and checks their exact residuals. The 66-dimensional space of stationary circulations has zero divergence and zero measured curl. Eight sources are dark on every face even if their charges clear. Five of those eight leave a positive stationary circulation energy. Two of those five actually clear in the sharp archive. Their matched preparations leave energies about 0.05274 and 0.07126 on this measure. An absent magnetic arrival can therefore accompany a changed electric field. Among the 29 magnetically active sources, the outgoing wave energies range from $1/12$ to about 0.16061. These are energies of the field difference from the reference. The absolute field work also depends on the background. [Source-specific rational energies](contact-survey.json) · [Absolute work and remote calorimetry](RADIATIVE_READOUT.md)

## Which observer sees the change?

A remote face shares neither owner with the source seam. With field step $h=1/3$, the magnetic difference starts at $B_0=0$, $B_1=-hCj$ and obeys $B_{n+2}=(2I-h^2CC^T)B_{n+1}-B_n$. At a face whose first nonzero entry of $(CC^T)^kCj$ occurs at $k$, the first magnetic response is at tick $k+1$ with coefficient $(-1)^{k+1}h^{2k+1}$. On an incident face component of dimension $m$, the first $m$ powers settle all-time darkness by Cayley–Hamilton. The receipt gives the count at each first arrival and every permanently dark face count.

Of the 37 sources on a clearing preparation, 27 can signal a remote face, two affect only faces touching the source, and eight have zero measured curl. To fix a receiver without consulting the wave amplitude, select a reachable remote face at greatest dual-graph distance from the incident faces and break ties by the stored face addresses. At each tick from 0 through 64 the receiver subtracts the reference face reading from the source face reading, then rounds the difference to the nearest $2^{-24}e$ with ties to even. This finite instrument resolves 23 of the 27 signals. Restricting to the 20 archived sharp clearing branches, 17 have remote responses on the matched replay and 14 cross the nominated receiver's threshold in time. The 17 archived nonclearing branches make no pulse on this initial field. Direct native field updates reproduce the first arrivals on all 188 faces for each of the 37 sources and all 1,755 binned readings at the 27 nominated receivers. [Receiver traces](contact-survey.json) · [Independent field and mutation controls](test_contact_survey.py)

Booking an exchange of two opposite single stocks produces the same final endpoint stocks and signed current as the clearing strict branch for every incoming flux. With matched initial fields, all subsequent remote field readings agree. The original source loads and the strict collar distinguish the two preparations. [Booked exchange control](test_contact_survey.py)
