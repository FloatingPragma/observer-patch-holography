# How much memory does a linear field description need?

**1 · Preparation.** Both [L3 histories](../circulation/L3.md),
separately after sealing. Same reference interval per origin label.
The 16-step test leaves a missing force. Measure whether additional
memory is necessary in an entire class of source-driven models.
This is a follow-up on known records. Use labels 32 to consent.
Take contiguous disjoint blocks of 4, 8, 16, 32 and 64 readings.
Ignore only an incomplete last block.

**2a · Model.** A linear affine description has an arbitrary start
for each block, $d$ real memory coordinates, constant coefficients,
the actual projections of signed transfers as inputs and the observed
electric and magnetic components as outputs. Allow direct dependence
on inputs within the same write. Require no other forcing and no
innovations besides calibrated measurement noise. Even allow a free
affine map of all transfers within a block to all its outputs.
The unknown start contributes a fixed subspace of dimension at
most $d$ to the time sequence. That restriction survives projection
off the supplied input columns across blocks.

Test three fully coupled systems with the first 3, 8 or 15
graph modes. Also test each of the four positive eigenspaces
within these modes separately, treating its components as
independent channels with the same scalar dynamics. In the
latter model allow different starting values and constant
offsets per component. The identical dynamics must hold in
a fixed orthonormal frame. Use a common scalar block map
for the projected inputs. Isotropy here restricts couplings
and is stronger than the general coupled model. No pooling
between spheres.

**Comparison.** Remove the observed input columns and offsets.
Whiten the two instruments. Use the exact electric balance to
retain just the columns for the opening electric reading and
one magnetic kick per write, with all later electric readings
informing those columns as well. For each possible order,
sum the squared residual after its best low-rank approximation.
Bound this above under that order by the squared noise outside
a fixed true signal space. Leave no usable blocks as unresolved.
Report the first order retained with 0.01 across 70 tests.
For each panel overestimating the order requires rejecting
the true order itself. Keep every panel.

**2b · Scope.** Two canonical coordinates per component
suffice for a simple wave mode. An excess could come from
other angular modes, internal transport, delayed response,
a changing medium, interactions or external sources. It
does not count radial layers, dimensions or species.
