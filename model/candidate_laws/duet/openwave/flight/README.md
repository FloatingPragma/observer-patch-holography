# What can a phase at cancellation tell the other observers?

**Observer 4 can recover the incoming orientation from
[three local payment rates](DECODE.md).** The [first tick](LOCAL.md)
is enough on repeated preparations. A [controlled approach](RETRY.md)
keeps all waits and detector outcomes and reaches the same
[funded meeting](FUNDED.md). After release, even the
[winning group's name](RACE.md) retains a small signal. The two
groups share the meeting observers.

**When does the meeting start a payment?** If every face was stable
on the [0–13 preparation](TRIGGER.md), one face pays precisely when
the meeting contact is blank and its ends have equal contact distance
from 0. [Five of 51 eligible free meetings](RECORDS.md) did this.
Three [payment probabilities](POLARIZATION.md) also reveal the
incoming polarization in a separate calibration. The [payment
reports](COMPASS.md) also recover the map used to predict the
later releases.

**On 128 free releases, actual prices and a separate two-unit
calibration predict the sum of the remaining payments.** A second
reader recovers the same sum from four calculated phase distributions,
the traveller's clock record and the partner's bills. With only 16
draws per phase its contrast test recovers 2 of 128. All these tests use
[Duet L0](../../SPEC.md). The final law remains open.

| Question | Observer comparison | Evidence |
| --- | --- | --- |
| Can a charge carry a phase beyond a written contact? | At matched prices and ready rates, reversing both signs changes the contrast at 2 from −.437 to −.673. | [Matched crossings](MATCHED.md) |
| Does the same rule work on freely chosen paths? | With no contact chosen after launch, predict the terminal work and phase at all 20 possible receiving homes. | [Free releases](FREE.md) |
| Which readers can see it? | The travelling hand and the one going the other way have opposite link phases. Signed bills reproduce both on every exchange. | [Local equivalence](BILLS.md) |
| What reaches other observers? | The recovered phase gives the total credit outside the past of the meeting. In 79 of 128 histories this includes a later payment. | [Payment balance](BALANCE.md) |
| Must that credit follow the meeting? | Two orders give exactly the same local records. A five-unit payment at 7 and the meeting have no agreed order. | [Order control](ORDER.md) |
| What remains once the observers agree that the faces are stable? | Two contacts starting at 0 predict the contact at 13, with five units stored across the sphere. | [Six possible paths](RESIDUE.md) |
| Can a specified listener tell? | For a separate 0–1 pair, 7 and 16 see two payments on one face after a double winding and none after a retracing. | [Two listeners](OUTGOING.md) |

**Implications for OpenWave.** This adds an energy check to OW-08 and
a test of freely carried phase to OW-03 and OW-30. Both a direct
edge coupling and a response to the signed payments give all these
readings. The payment test counts work already stored on the way to
the meeting. It establishes neither the electric identity of the
signs nor the radiation channels of annihilation. The phase test
uses a supplied reference. It fixes no inertial energy, physical
wavelength or massive dispersion. Independent tests of spatial
force and transverse propagation remain open for OW-20 and OW-29.
No grade or official result changes.

## Reproduce

From the repository root, the first command checks all receipts.
The other two separately replay the unsteered trials, including
settlement and previous-version delivery. No new random sample is drawn
on a replay. The Lean files check the finite implications under the
stated hypotheses.

~~~sh
python -B -c 'from model.candidate_laws.duet.openwave import flight; print(flight.checks())'
python -B -m model.candidate_laws.duet.openwave.flight.launch
python -B -m model.candidate_laws.duet.openwave.flight.journal
python -B -m model.candidate_laws.duet.openwave.flight.compass --replay
cd Lean
lake env lean ../model/candidate_laws/duet/openwave/flight/Transport.lean
lake env lean ../model/candidate_laws/duet/openwave/flight/Balance.lean
lake env lean ../model/candidate_laws/duet/openwave/flight/Race.lean
~~~
