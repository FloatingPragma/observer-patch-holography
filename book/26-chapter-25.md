# 25. Why Does Gravity Look Like Geometry?

The crew of the International Space Station float about four hundred kilometers above the ground, where the Earth's gravity is close to nine tenths as strong as it is at the surface. Gravity has kept hold of them. The station and everybody aboard are falling around the planet together, and that is the whole of the trick.

Albert Einstein worked this out in the autumn of 1907. He was examining patents in Bern and owed Johannes Stark a review article on relativity for a yearbook of radioactivity and electronics, and he was assembling it at his desk in the office when the thought arrived that he described fifteen years afterward, in a lecture in Kyoto on December 14, 1922, as the happiest of his life. If a person falls freely, he will not feel his own weight.

Every other influence in physics discriminates. A magnet lifts a steel paperclip and does nothing at all to an aluminum one of the same mass, because the response depends on what the object is made of. Gravity pulls harder on a heavier object by exactly the factor that makes a heavier object harder to shift, the two cancel, and everything falls at one rate, which is why David Scott could stand on the Moon in August 1971 with a hammer in one hand and a falcon feather in the other and drop them together for the camera. Write the description in a frame that falls along with everything else and gravity drops out of it.

The sharpest test of that cancellation flew between 2016 and 2018 in a French satellite called MICROSCOPE, which carried two hollow concentric cylinders, one of a titanium alloy and one of a platinum alloy, around the Earth in an orbit continuously corrected so that nothing but gravity acted on the pair. Electrostatic forces held both cylinders in place. The size of those forces reports any difference in how the two of them fall. Five months of usable free-fall data came out of two and a half years in orbit. The difference in acceleration between titanium and platinum came out at one and a half parts in ten to the fifteenth, with a statistical uncertainty of two and three tenths in the same units: a null result at the level of one part in a thousand million million.

So gravity belongs to the place rather than to the thing. Which leaves two questions. Why does an influence that treats everything identically turn out to be a shape, and what decides how much shape a given lump of matter makes?

## Two walkers on the equator

Two people stand on the equator, a kilometer apart. Both face due north. Both are told to walk straight ahead and never turn, with no course corrections and no navigating.

They collide at the North Pole, about ten thousand kilometers later.

Both of them walked straight the whole way. The gap between them closed from a kilometer to nothing, at an accelerating rate over the last stretch, and no force acted on either walker at any point in the trip. A cord tied between them would have gone slack rather than taut. The convergence is a fact about the surface they crossed. They can establish it without ever seeing the Earth from outside, with nothing more than a tape measure between them. Send a third walker off from a point between them and the same thing happens to each of the three gaps at once. That is what makes the effect a property of the ground rather than an agreement between two people.

The path you get by going straight ahead is called a **geodesic**. On a flat floor it is a straight line, on a sphere it is a great circle, which is why the flight from London to Tokyo goes over the Arctic and why that route looks bent on a wall map. Two geodesics that set off parallel and end up crossing is what curvature means. The walkers measure it from the inside.

Free fall is walking straight ahead. Two ball bearings released side by side above the Earth converge, and the amount they converge by is a fact about where they are rather than about what they are made of, which is what MICROSCOPE measured to one part in a thousand million million. Nothing in the account calls for a sheet with a weight on it, and nothing bends into a further dimension for the bending to happen in.

Release a small ball of particles, all at rest with respect to each other, and let them fall. The ball's volume changes. John Baez and Emory Bunn, in the *American Journal of Physics* in 2005, wrote Einstein's equation as a sentence about that ball: the rate at which it begins to shrink is proportional to its volume times the energy density at its center, plus the pressure in each of the three directions at that point.

## The equation, read rather than solved

The whole of that, in the notation the textbooks use, takes one line.

$$G_{ab} + \Lambda\, g_{ab} = 8\pi G\, T_{ab}$$

That says the shape of the world at a point is fixed by what is sitting at that point.

The letters $a$ and $b$ each stand for one of the four directions, one of time and three of space. Four directions taken two at a time gives sixteen pairs, and swapping the two directions of a pair changes nothing, leaving ten of the sixteen independent, so that single line is ten equations. The object $g_{ab}$ is the **metric**: ten numbers at every point of the world that turn a pair of directions into their contribution to chapter seventeen's interval, which makes the metric the ruler, the thing that says how much time and how much distance separate two nearby events. The object $G_{ab}$ is a particular combination of the rates at which those ten numbers change from point to point, assembled so that its own bookkeeping closes automatically, with nothing leaking in or out. On the right, $T_{ab}$ is the stress: energy density, momentum flow and pressure, everything that is there. And $8\pi G$ carries Newton's gravitational constant, which fixes how much bending a given amount of energy buys.

The one term that spoils the arrangement is $\Lambda$, the cosmological constant, which multiplies the metric itself and has nothing on the other side of the equals sign to account for it.

Einstein reached the equation without that term in November 1915, by requiring that it reduce to the old law of gravity for weak fields, that it not depend on the coordinates anybody chose, and that both sides conserve what has to be conserved. Those requirements narrow the possibilities to one. They do not say why geometry should respond to energy in the first place.

## Four pages in 1995

Ted Jacobson's paper occupies pages 1260 to 1263 of volume 75 of *Physical Review Letters*, titled "Thermodynamics of Spacetime: The Einstein Equation of State."

He needed three things. An observer who accelerates steadily has a horizon behind it, a boundary past which signals never arrive. A horizon carries an entropy equal to a quarter of its area. And an accelerating observer finds empty space warm, at a temperature set by its acceleration. Then Clausius's relation, which is the first thing anybody learns about heat: the heat flowing into a system, divided by the temperature it arrives at, equals the entropy that heat buys.

Jacobson's move was to demand that this hold on every one of those horizons. A black hole has one. So does the air above your kitchen table, and so does every other point of the world, one horizon for every direction an observer passing through that point might accelerate in.

Matter crossing such a horizon carries energy, so it delivers heat. The horizon's entropy is a quarter of its area, so the entropy change is an area change. The temperature is the one the accelerating observer reads. Insist that heat over temperature equals the area change at every point and in every direction at once, and the geometry has no freedom left: it has to distort in exactly the way that keeps the accounts straight everywhere, and that distortion is Einstein's equation, coupling constant included.

Jacobson brought the area law and the temperature in from outside, and the third ingredient, the demand that the books balance on every horizon at once, he postulated. This world supplies all three. Chapter twenty-four counted a region's memory on the screen around it and found a quarter of the area in Planck units. Chapter twenty-one showed that the flow a region's own state determines is the boost of an accelerating observer, running at the temperature that observer reads. That leaves the demand, and it is the interesting part, because here it is no demand at all once the records fill their stock. The stock is a count of joint records, and the chain takes settled records to fill it. On the repair law that premise is open research: its complete journals sit at a unique entropy optimum for a reference built with the same pole weights, and no record of the law reads an entropy and area ceiling for a region, or a stock filled to it.

## Two maps of one town

One thing has to be cleared away first. It is tempting to think that observers who agree on every record they share have thereby agreed on everything, curvature included. They have not. Two maps of the same town can agree on every street name and disagree about how steep the streets are. The spacetime paper builds two geometries on exactly the same shared records, one obeying Einstein's equation and one violating it, and the construction is checked in Lean. Agreement fixes what observers share. Gravity needs one more fact about the records, and the fact is chapter twenty-four's full boundary.

## Holography, entropy, gravity

Picture two people carrying out the same survey. They compare the readings on their clocks and rulers, and both measure the surface and volume of a small region. What would their instruments have to show for a change in that region's information to imply a change in gravity? The proof has four links, each with a measurement or a mathematical condition behind it.

The ball is read off a surface. Chapter fifteen reconstructed each observer's ball from the waves and records on its own patch, so everything the ball holds is written on the surface around it.

The surface holds so many records and no more. Chapter twenty-four counted them. What the inside records and what the boundary leaves open draw on one stock, area counts bits at a fixed rate, and the chain takes a settled region to fill the stock.

More inside means less boundary. Let the inside of a full ball gain entropy while its volume stays the same. The stock cannot grow, so less is left open, and the area that counts what is left open has to shrink. Picture a flat round sheet that bends into a bowl: the same sheet, with a shorter rim. Less boundary around the same volume is curved space.

Every observer's ball balances at once. Observers passing through one event at different speeds each have a ball around it, and all of their books balance together only in a geometry that bends where energy is, by the amount Einstein's equation says.

That is the holographic principle of 't Hooft and Susskind run together with Jacobson's thermodynamics of spacetime, on the records of observers instead of on a spacetime given in advance. The rest of the chapter takes the steps one at a time.

## Why every small ball has settled

Chapter fifteen read a ball off a patch, and chapter twenty-four put its memory on the surface around it. Every observer reconstructs a three-dimensional ball around itself from the records on its own patch of the screen, and whatever that ball holds was written on the surface around it, so its information has to fit there. Gravity lives on the scale of those balls, large compared with a single contact of repair, where every small region has finished settling: whatever could relax has relaxed. It is a statement about settled regions, which is why it appears when the description is coarse-grained and has nothing to say at the grain itself.

What does a settled region hold? Chapter twenty-three answered that for heat. Among all the descriptions that agree with what has actually been settled, a repair step keeps the one that adds nothing else, the one with the largest entropy. For a small ball the settled facts are the records on its boundary. Everything the rest of the world can learn about the inside arrives through that surface, so the boundary records are the whole of the constraint, and the settled ball holds the largest entropy those records allow.

Count everything a ball holds. Its entropy has two parts: what the contents hold, and what the boundary holds. The second part is chapter twenty-four's count, a quarter of the boundary area in Planck units, because the screen around the ball is made of patches that each hold the same amount of memory. The sum of the two is the **generalized entropy**. The surface caps it. For a ball of a given volume it can never pass a ceiling set by that volume, because everything inside has to fit on the boundary, and a settled ball is one that has reached the ceiling.

One more thing has to be held fixed, and that is the volume: the volume of the ball the observer reads off its own patch. Comparing the settled ball with a slightly different ball of the same volume compares two ways of arranging the same reconstructed room. That is the only comparison that means anything here, since a ball with more room in it is simply a bigger ball.

A quantity that can never pass a ceiling, and touches it, has no slope where it touches. Move it a little either way along any path that keeps the volume fixed, and a first-order change in one direction would be a first-order rise in the other, straight through the ceiling. So in every settled ball the first-order change of the generalized entropy vanishes, in every direction that keeps the volume fixed. A theorem checked in Lean states it in exactly that form. That is the whole of the stationarity gravity needs, and it holds wherever the records sit at the top of their stock.

Jacobson came back to the problem in 2016, in volume 116 of *Physical Review Letters*, with a sharper version of his argument. He asked that the entanglement entropy of every small ball of empty space be at its maximum at fixed volume, and showed that Einstein's equation follows. He had to postulate the maximum and called it a hypothesis about the vacuum. Here the ceiling is the surface the records were written on, and touching it is what the word settled means.

## Heat that buys entropy

Settled is different from empty. Put a little energy into the ball and the entropy of its contents moves. By how much?

Chapter sixteen priced a description against a reference by its relative entropy, the extra questions per state the description costs. It is never negative, and it is zero exactly when the description is the reference. Picture it as a bowl with the settled state at the bottom. Near the bottom of any smooth bowl the height grows as the square of the distance: go a tenth of the way out and you have climbed a hundredth. So a small disturbance of the settled state changes the relative entropy at second order and leaves its first-order change at zero.

Written out, the relative entropy of the disturbed state against the settled one is the change in the region's energy, read on the region's own clock, minus the change in its entropy. Chapter eighteen made that energy the generator of the region's own flow. A difference whose first-order change is zero is a difference of two first-order changes that are equal.

$$\delta S = \delta \langle K \rangle$$

Here S is the entropy of the ball's contents, K is the generator of the ball's own clock, the angle brackets take its average over the ball's state, and the delta marks a first-order change away from the settled state. The entropy the contents gain equals the energy that came in, counted on the clock the ball keeps for itself. That is Clausius's relation, heat over temperature equals entropy, with the temperature folded into the clock. It follows from the bowl having a bottom.

## Where the eight and the pi come from

Take a small ball around a point, in the rest frame of one observer, and do the bookkeeping.

The contents side first. The ball's own clock is a flow that holds the ball's edge fixed and carries its inside toward the future, the counterpart for a ball of chapter twenty-one's boost. It works hardest at the center and not at all at the edge, so it weights the energy density at each point by the difference between the squared radius of the ball and the squared distance from the center, divided by twice the radius. Integrating that weight over the ball gives four pi times the fourth power of the radius, divided by fifteen. The integral takes one line, and the fifteen comes out of it.

One factor remains. The ball's flow closes up on itself after a turn of two pi in its own parameter, which is the same fact that makes an accelerated observer read a temperature equal to its acceleration divided by two pi, in units where the speed of light, Planck's constant and Boltzmann's constant are all one. Reading the flow's parameter as energy brings that two pi in, taking the matter side to eight pi squared times the fourth power of the radius, divided by fifteen.

The geometry side. Alfred Gray and Lieven Vanhecke, in *Acta Mathematica* in 1979, worked out how the size of a small geodesic sphere depends on the curvature around it. The piece of that needed here says that if you hold the volume of a small ball fixed and raise the curvature, the area of its boundary falls by four pi times the fourth power of the radius, divided by fifteen, times the change in exactly the curvature combination that stands on the left of Einstein's equation. Curving the surroundings costs boundary area.

Add the two changes and set the sum to zero, as a settled ball requires, remembering that the area enters the generalized entropy divided by four times Newton's constant. At leading order every appearance of the radius cancels. Both fifteens cancel. What is left is eight pi squared on one side against pi over Newton's constant on the other, and their ratio is eight pi times Newton's constant, the coupling in the field equation. Nothing was fitted to get the eight pi.

That gives the balance in one observer's rest frame. Every observer passing through the same event, at any velocity, has a small ball of its own, and every one of those balls is settled. Written out in terms of the velocity, each balance is a polynomial of degree two. A polynomial that vanishes throughout an open range has every coefficient equal to zero, and the coefficients are the components of the field equation. Every observer's balance holds at once, and the field equation holds as a tensor, up to the one term the light rays below are blind to.

## A geometry that can respond

The balance cannot hold in a geometry that never moves. Send energy across a ball along a light ray and the entropy of the contents moves at first order, so the boundary area has to move by the opposite amount, or the ball would push through its ceiling on one side. Something has to give, and the only thing left to give is the shape.

Read in chapter fifteen's terms, the ball an observer reconstructs from its patch contracts. An entropy gain inside a settled ball, larger than the errors of the readings, forces a smaller boundary at the same volume, and a theorem checked in Lean pins the lost area, counted in units of memory, to that gain within the errors. Information has to fit on the surface; give the inside more of it, and the surface that holds the same volume has to shrink to stay settled.

The response is specific. If the area of a spherical slice is four pi times a radius squared, energy passing along an affinely measured light ray changes the second derivative of that radius by minus four pi times Newton's constant, times the radius, times the null stress. Light rays crossing a region that holds energy converge, the way the two walkers did. That is the focusing part of Einstein's equation, and it is what the settled count requires of the geometry.

The balance counts energy and has no other column. The ball's own clock weighs whatever is inside by the energy that clock assigns. Heat counts, light counts, the pressure of a gas counts, and so does every pattern that lasts, the particles of chapter twenty-eight among them. The area answers to all of it in the same way. The geometry has no way to ask whether the energy is titanium or platinum, which is the equivalence principle, and why MICROSCOPE found nothing at one part in a thousand million million.

## Every observer at its own center

The balance is local. It concerns small balls around one event, and each observer surveys its own ball, centered on itself, with its own reference at the center. So the theorem holds at the event of every observer who makes the comparison, and no observer has to borrow anybody else's map to read the law of gravity where it stands.

The spacetime paper works this through as a finite theorem. At the center of an observer's ball, read with a reader calibrated in the theorem's units, the curvature of the reconstruction that the observers share equals the source their journals record, exactly, at a finite strength of the source and in every frame, and at the order where the balance is taken the entropy gained inside and the area lost at fixed volume cancel. Further out, one observer's map has to stretch to cover events that are the centers of other observers' maps. How it stretches is a question about the ruler, and a clock at the far event answers it. Gravity itself is read where each observer stands.

## A gas law without molecules

Jacobson ended his abstract with a sentence that has been argued over for thirty years: it may be no more appropriate to canonically quantize the Einstein equation than it would be to quantize the wave equation for sound in air.

Pressure times volume equals a constant times temperature. Émile Clapeyron put it in that form in 1834. It held up in every laboratory in Europe through the rest of the century without containing a single molecule. In 1908 Jean Perrin put grains of gamboge resin in water under a microscope, counted how the population thinned out with height, and got Avogadro's number out of the count, which finished an argument about whether matter came in pieces at all. Wilhelm Ostwald, who had spent a career arguing that atoms were a bookkeeping convenience, gave that position up in the preface to the fourth edition of his own textbook in 1909, citing Perrin by name. The gas law did not change a symbol, because it was never a claim about molecules. It is a claim about a gas that has settled down, and stays true whatever the gas turns out to be made of.

Einstein's equation belongs on that shelf. It is the equation of state of settled records, true of any region that has finished settling, whatever its records are written in. Quantizing the metric in the hope of finding the atom of space resembles quantizing the pressure of a gas in the hope of finding the molecule. The pressure is real enough to lift a piston, and it belongs to a settled state rather than to a constituent. The constituents of space are the records, and they were never in the metric.

With the smooth metric in place, the 1907 thought has its usual precise meaning. A freely falling frame removes the connection at a point, while tidal curvature remains. For pressureless matter with nonzero density, conservation of the stress makes the flow geodesic. The walkers return as a consequence.

## Nine light rays

Everything in the argument crossed a horizon, and horizons are made of light rays.

The horizon probes in this argument evaluate stress along a light-ray direction. The stress takes two directions and returns a number. Feed it the same null direction twice and you get the number the balance uses.

The cone those rays travel on is chapter twenty-two's first response. Disturb the field in one region and read a detector in another, and the detector's response is exactly zero until the clock reaches the distance between the two regions, and switches on after that.

Ten numbers describe the stress at a point. Light rays report one number each. How much of the stress do the rays determine?

A symmetric object that reads zero along every light ray has to be a multiple of the metric, and nothing else. So the rays pin down nine of the ten numbers. What they leave undetermined is a multiple of the metric.

For readings from one symmetric tensor, nine directions do it. Take the six rays that travel along one axis at a time, forward and backward along each of the three. Then take three more that share their motion equally among all three axes, each space component equal in size to one over the square root of three, with the signs plus plus plus, plus plus minus, and plus minus plus. The six axis rays never pick up the cross terms, the entries pairing one space direction with a different one, because a ray running along a single axis has no second direction to pair it with. The three tilted rays are there for those, and their three sign patterns read the three cross terms off one another. Nine light rays, nine numbers, one system of linear equations to invert. Its determinant is exactly eight thousand one hundred and ninety-two over twenty-seven, or two to the thirteenth over three cubed. A determinant that misses zero is a system that inverts, and this particular inversion is stable: small errors in the nine readings stay small in the nine numbers recovered from them.

Any nine numbers fit that system, so the fit alone does not show that the readings come from a tensor: a tenth ray, or a hundredth, has to land where the recovered tensor says it will. Given the geometric and stress tensors, balance along the nine rays fixes the field equation up to a multiple of the metric. Conservation makes that multiple constant on each connected region. That term is the tenth number.

## The vacuum and the tenth number

The vacuum is the settled reference, and it looks the same to every observer however fast that observer moves, so its contribution to stress is a number times the metric.

Contract it with a light ray. The metric evaluated on a light-ray direction twice is the interval of a light ray with itself. That is zero: chapter seventeen defined a light ray as a separation whose interval is exactly zero. So the vacuum's contribution to what a light ray reports is a number times zero.

Exactly zero, for any vacuum energy density whatever, however enormous, and zero by the definition of the probe rather than by a cancellation between large terms.

The single direction the light rays cannot see is exactly the direction the vacuum's energy points in. That is why the cosmological constant survives in the field equation as a term nobody derived: the small-ball calculation that produced everything else on the left-hand side is built out of horizons, horizons are made of rays, and rays are blind to it.

A naive Planck-scale cutoff on quantum zero-point energies gives a vacuum energy density around a hundred and twenty orders of magnitude larger than the one inferred from the sky, whose cosmological constant is about 1.1 times ten to the minus fifty-second per square meter. The local balance never sees that number, so nothing ever had to cancel it.

Chapter fifteen fixed it from the other side. Take the screen as the horizon an observer reads around its ball. In the vacuum case a horizon of area A goes with a cosmological constant of twelve pi divided by A, so the tenth number in that observer's description is set by the size of the screen, and nothing else enters. The one premise is that the screen is the horizon the observer reads. The hypothesis this book proposes places our Universe on the sphere formed by subdividing the original twenty triangles 202 times (called level 202), the one level that astronomical distances and the ages of old stars admit, since one level more or fewer changes the cosmological constant by a factor of four. Chapter twenty-nine follows the count through to the sky.

## Newton's constant is an area

Boundary entropy is the area divided by four times Newton's constant, in natural units. Read that from right to left: Newton's constant is the area divided by four times the entropy. It is the area scale for counting distinguishable states. With the measured gravitational conversion, one square meter of boundary holds an entropy of order ten to the sixty-ninth.

Chapter thirteen counted readings without assigning a width in meters, and the screen joins the two. Give a cell an area of so many small area units, and entropy equal to a quarter of that same number. Divide its area by four times its entropy and the number cancels, leaving the area unit. The cancellation is exact, whatever the number is. Chapter twenty-nine reads it for the cells of our sphere: about 1.631 Planck areas each.

So Newton's constant is the unit of area: the piece of screen that holds a quarter of one natural unit of memory. Its square root is the gravitational length.

The measured Planck area is 2.61228 times ten to the minus seventy square meters, with square root 1.6163 times ten to the minus thirty-five meters. Multiply that area by the cube of the speed of light and divide by Planck's constant over two pi, and the measured gravitational constant comes back: 6.67430 times ten to the minus eleven cubic meters per kilogram per second squared. Those are the laboratory's numbers, and in this world they describe one object, the size of the piece of screen that holds a quarter of a natural unit of memory.

The figure carries meters, kilograms and seconds, which people chose. The relation it encodes, area against memory, survives every change of units. The laboratory figure itself is known poorly. Newton's constant is the least precisely known of the fundamental constants by a wide margin, measured to five figures where the electron's magnetic moment is known to twelve, because gravity is feeble and everything in the laboratory has mass. MICROSCOPE measured gravity's indifference to what falls at one part in a thousand million million, and gravity's strength is known to twenty-two parts per million, ten orders of magnitude worse, because a difference between two cylinders nulls out everything the two have in common and a magnitude has to be assembled out of a kilogram, a meter and a second.

## Order, number and curvature

Chapter seventeen got flat spacetime out of an order and a number: who read whom, and how many records there are. Curved spacetime comes out of the same two.

Start with the order. Within the distinguishing Lorentzian manifolds covered by the theorems of Hawking, King and McCarthy and of Malament, causal order determines the conformal geometry. It fixes the light cones but leaves a local scale, because multiplying the metric by a positive function leaves those cones unchanged. A volume measure fixes that scale. Record order converges to the causal order and record counts converge to the volume, on one common refinement, and for a population supplied to sample the volume evenly the two together determine the metric, curvature included. The order alone fixes no geometry, and the homes of the repair law show why the second ingredient is needed. On the sphere of 80 homes the dependencies of all 1,200 recorded events form one order, and a curved space of three dimensions with one time can be built in which the possible paths join exactly the recorded chains ([field study](https://github.com/FloatingPragma/observer-patch-holography/blob/main/model/candidate_laws/janus/FIELDS.md#curved-spacetime)). The geometry is constructed to fit the order, other geometries fit it as well, and no tick is given a duration in seconds. The records do not select the geometry, and the choice falls to clocks, ranges and light. Reading volume off a count of events, the second ingredient, is open on the law, and so is a metric fixed by independent ranges and clocks.

Spatially flat homogeneous expansion, the chart the standard cosmological reconstruction uses, shows the division of labor. In conformal coordinates its metric is the flat metric multiplied by the square of a growing scale factor. The cones are the same at every value of the chart's time coordinate, while the four-volume density grows as the fourth power of that factor. Record counts sampling equal small conformal-coordinate four-volumes have a density ratio equal to the fourth power of the scale-factor ratio. For comoving emission and reception, the fourth root of that ratio is one plus the redshift.

Curvature in general is more than one growing number, and counts measure its effect on volume through the small-diamond expansion. They measure areas as well. In a three-dimensional population with an all-neighbor read law, the reads crossing a plane approach a surface count with density equal to a quarter of pi times the square of the population density times the fourth power of the reach, an integral checked in Lean. Counted at one natural unit of memory per crossing read, a calibration the construction declares, that surface count is an area law of the kind chapter twenty-four found.

Order, volume, boundary area, the first law and the region's own clock all come off one repair history, and the settled balls tie them together. Ten numbers at every point, a rule fixing how they answer to stress, the factor eight pi from the ball calculation, and an area scale that is Newton's constant. In that description free fall is going straight ahead, and the two walkers on the equator were doing physics the whole way to the pole.

## What a pull has to show

Each link in this chapter's chain is a theorem, and each names a reading. Hold a ball's proper volume fixed. If its entropy plus a fixed multiple of its boundary area can never pass a ceiling set by the volume, and the settled ball sits at that ceiling, then every small change the ball admits leaves the total where it was, and an entropy surplus beyond the measured errors forces a smaller area at the same volume. Measure the area deficit, the entropy response and the stress in ten directions of time, and every component of Einstein's equation is bounded by the errors of those readings, with Newton's constant fixed by the multiple. Outside an extra store of energy, the field then pulls a test body inward by Newton's constant times the extra mass over the square of the distance.

Six readings carry the chain: proper geometry and clocks, the entropy response of a region, a stress that is conserved, stationarity at fixed volume, the same ten frames at every radius, and one coupling for everything, with its vacuum term. On the repair law the first reading is partly in hand and the other five are open research. Its records give one causal order with a curved geometry constructed to fit it, and clocks and rulers that calibrate that geometry independently of the order are open. No observer of the law has taken the entropy response of a region, a conserved stress, the stationarity at fixed volume or the ten frames, and no record of the law fixes one coupling. The balance of entropy and area is open on the law's records.

The finite theorem relating the information inside and outside the boundary, checked in Lean, says what those two readings must show. When an observer's record gains entropy, the count of ways the world outside could have completed that record falls by the same amount to first order, so the budget balances without any detector of gravity. At a settled reference, the observer's entropy added to a calibrated multiple of the area of the ball it reconstructs has no first-order slope.

A reconstructed ball is a geometry of distinguishable records. Laying a ruler along it in meters is the open link, and the chain names what the ruler must find. One bit of memory is worth an area of four times Newton's constant times the logarithm of two. A survey taken around a ball, measuring area and keeping volume fixed, has to find that the area lost, counted at that rate, equals the entropy gained inside, and the stress of the same source has to be read on the same ball in ten frames. Chapter twenty-four showed why radial readings cannot stand in for that survey: ranges, clocks and volumes leave the area free. The status is plain: the exchange of entropy for area and the contraction are theorems, and Einstein's equation follows by theorem in ten frames. Two premises are open research on the repair law: the balance of entropy and area is unread on its records, and observers have to carry free rulers and clocks in those ten frames. The survey and the ten frames are the measurements that discharge them. The theorem states what they must find, and once they find it the chain earns Einstein's equation even where the pull lies below anything a detector could resolve.

## Extra gravity without a new particle

Astronomers weigh a galaxy twice, once by the light of its stars and gas and once by how fast things orbit it and how much it bends passing light. The second weight comes out larger, and the difference usually goes by the name dark matter. The ball's budget says where to look for it. Records that two observers hold together, and that neither can read alone, enter the same balance. Such a shared record is in the budget and on no inventory of glowing matter. The gravity theorems say what that source does when the balance and geometry conditions of this chapter hold: two preparations with the same ordinary stress, differing only in what their observers share, differ in geometry by eight pi times Newton's constant times the stress of the shared record, a theorem checked in Lean. An instrument that can establish the shared-record source specified by the theorem can close that part of the proof, even if the corresponding change in the orbit is smaller than it can detect. Where the surface is full, the entropy that the inventory leaves out is itself the source, a second theorem, and clocks, orbits and light answer to it at the ordinary coupling, as they answer to matter. The word shared promises no pull by itself: the sign of the difference from a reference has to be read. No new particle is needed.

Two more rules, supplied for the comparison with galaxies, set how that extra mass spreads around a galaxy. Scale every distance by a common factor and the extra enclosed mass scales by the same factor, and independent sources add like the sides of a right triangle. Together they give flat rotation curves and a fourth power of the orbital speed that grows in proportion to the visible mass. Split 115 galaxies into five groups, fit the one acceleration scale on four and apply the profile to the fifth, so that no galaxy meets a constant it helped to fit. Over 960 radii the profile gives the rotation curves to within a factor of about 1.4 in acceleration, where visible matter alone misses by a factor of 4.9. The empirical curve of McGaugh, Lelli and Schombert, with one constant of its own, does as well, so the test supports the form of the law and says nothing about what carries the excess. With that scale frozen it overshoots six small, slowly turning gas-rich dwarfs and falls short of the bending of light in six of seven bins of one lensing survey, ten of the galaxies admit no common scale, and a flat expanding reconstruction of the sky asks the same source for at least 1.28 times the mass of the ordinary matter ([dark-sector paper](https://github.com/FloatingPragma/observer-patch-holography/blob/main/cosmology/oph_dark_matter_paper.pdf)). No observer of the repair law has read such a difference: a shared-record source and the sign of its difference from a reference are open on the law.

## An effective description

The geometric description is an effective one, a summary observers fit to settled records. Its field equation relates curvature to energy and momentum and leaves the mathematical rules of the other forces and the list of particles to be established. The port-current constraints of the next chapters, and the particles of chapter twenty-eight, take up those questions.
