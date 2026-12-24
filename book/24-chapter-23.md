# 23. Why Does Writing Something Down Cost Heat?

A solid-state drive has no moving parts, and it gets warm while it is being written to. Most of that warmth is ordinary electrical loss, and engineers shave it down every year. Underneath it sits a floor that no engineering removes, in any machine anybody has built.

The first limit of that kind turned up in steam. In 1824 a French military engineer of twenty-eight paid a Paris publisher named Bachelier to print six hundred copies of a book about steam engines, which the scientific community of the time did not read. Sadi Carnot's *Reflections on the Motive Power of Fire* runs to a hundred and eighteen pages and asks the question every engine builder in Europe wanted answered, which is how much work you can get out of a fire.

His answer has no pistons in it. The most work any engine whatever can deliver, per unit of heat it swallows, is fixed by two numbers: the temperature of the thing it takes the heat from and the temperature of the thing it dumps the remainder into.

$$\eta = 1 - \frac{T_{\text{cold}}}{T_{\text{hot}}}$$

The Greek letter names the efficiency, the fraction of the heat that comes out as work. The two temperatures are the hot source and the cold sink, both counted from absolute zero. Brass or iron, steam or air, a better valve, a cleverer linkage, a bigger boiler: the ceiling sits where those two temperatures put it and no engineering moves it.

Carnot got that while believing heat was a weightless fluid called caloric, which fell from hot to cold the way water falls down a millrace and did as much work on the way. Caloric does not exist. Every heat engine built since has come in under the number he got out of it.

Cholera reached Paris in the spring of 1832 and killed something near twenty thousand people in the city that year. Carnot caught it on August 24 and was dead within the day, at thirty-six. His belongings were burned as a precaution against contagion, and nearly all of his papers went with them. What survived was a set of working notes his brother Hippolyte published in 1878, in which the fluid had been quietly dropped.

Look at what the surviving formula says. An engine's ceiling depends on the temperatures and on nothing else. Chapter twenty-one reached the same quantity from the other end, out of an algebra and a state, with no furnace anywhere in the argument. So what is a temperature a count of, and what is the floor under the warm drive made of?

## The doorkeeper

On December 11, 1867, James Clerk Maxwell wrote to Peter Guthrie Tait describing a way to break the second law of thermodynamics using a hypothetical being.

Take a box of gas at one uniform temperature, divide it with a wall, and put a door in the wall. Temperature is an average: some molecules in there are moving fast and some slow. Station a being at the door with good eyes and a light touch. When a fast molecule approaches from the left, it opens the door and lets it through to the right. When a slow one approaches from the right, it opens the door and lets it through to the left. The door is weightless and frictionless, so opening and closing it costs nothing.

Wait. The right side heats up and the left side cools down, out of a box that started uniform. Then run Carnot's engine off the difference, and run it again, forever, in a box that nobody has done any work on.

Maxwell called it a finite being and later wrote that it was really a valve. William Thomson named it a demon in *Nature* in 1874, meaning the word in its Greek sense, a spirit working quietly in the background.

The demon survived every attempt to kill it for sixty-two years, because every attempt went looking in the wrong place. People examined the door, the hinges, the light the demon needed to see by. Leo Szilard moved the search in 1929, in a paper in *Zeitschrift für Physik* whose title says where he was looking: on the decrease of entropy in a thermodynamic system by the intervention of intelligent beings. He stripped the gas down to a single molecule in a box, with a partition dropped in the middle. The demon looks, records which side the molecule is on, and uses that one recorded fact to let the molecule push the partition outward and lift a weight. The work per cycle comes out as the temperature times the logarithm of two, out of a box at one temperature, from one bit of recorded information.

The books balance only if the bit costs at least what the bit earns. Rolf Landauer, at IBM, worked out in 1961 which operation carries the charge, in a paper called "Irreversibility and heat generation in the computing process." Looking can be done for free. Forgetting cannot. An operation that takes two distinguishable states of a memory to one state has thrown away the distinction. The distinction has to leave the device, because the only exit a memory has is heat. The floor he computed for that heat depends on nothing but the temperature outside the device.

$$E \geq k_B T \ln 2$$

E is the energy released as heat when one bit is erased, T is the temperature of the surroundings the erasing device sits in, and the constant converts a temperature in kelvin into an energy in joules. The logarithm of two is chapter sixteen's one question, the one you ask to tell two possibilities apart.

Put a room temperature into it, three hundred kelvin, and the bill for erasing one bit comes to 2.87 divided by ten to the twenty-first, in joules. A single photon of green light at a wavelength of 550 nanometers carries 3.61 divided by ten to the nineteenth, in joules, which is enough energy to erase about a hundred and twenty-six bits.

Charles Bennett finished the demon in a review of the thermodynamics of computation in 1982. The demon's memory is finite. It can run a few cycles free, filling that memory with records of which side each molecule was on, and then it is full, and to take another measurement it has to clear space. Clearing the space costs at least the temperature times the logarithm of two per bit, which is everything the molecule paid it. The demon was never an engine. It was a machine borrowing against its own memory, and clearing that memory cost the same every cycle.

Antoine Bérut and colleagues put the number on a bench in 2012 and published it in *Nature*. A silica bead about two micrometers across, held in an optical trap shaped into two wells, one well for zero and one for one. Push the bead into a known well and you have erased a bit. Measure the heat that leaves. As the erasure cycles were slowed down, the mean heat per erasure came down onto that value and did not go below it.

Chapter three listed three requirements for anything that counts as an observer, said that an observer pays for what it forgets, and left the price of one forgotten bit unstated. That is the price.

## Four laws, numbered out of order

Thermodynamics has four laws. They were not discovered in the order they are taught.

Start with the one everybody uses without noticing. Nobody has ever established that a bath and a bowl of soup are at the same temperature by putting the soup in the bath. You put a thermometer in the soup, wait, read it, then put the same thermometer in the bath, wait, read it, and compare two numbers taken minutes apart with an instrument that has been in contact with each and never with both at once.

That procedure is a bet on transitivity. If the thermometer settles with the soup, and the same thermometer settles with the bath, then the soup and the bath will settle with each other. The bet is a law: two systems each in equilibrium with a third are in equilibrium with each other. Ralph Fowler and Edward Guggenheim wrote in 1939 that it "could with advantage be known as the zeroth law of thermodynamics," the other three having been numbered decades before anybody noticed this one was doing work underneath them.

Transitivity is what makes temperature a number. A relation that is transitive, and symmetric, and holds between a thing and itself, sorts everything in the world into classes with nothing left over, and classes in a row can be labeled by numbers on a scale. Without transitivity you could say that this is hotter than that, pair by pair, and there would be no scale to write either of them on, no degrees, no thermometer, and no sentence of the form "the water is at 47 degrees."

The first law gets taught as bookkeeping, in two terms. The energy of a thing changes when heat flows into it and when work is done on it, and heat and work are the two channels. Work moves the energies of the available arrangements while the odds over them stay put. A piston does that. Heat changes the odds while the energies stay put. Contact with a flame does that. Do both at once in one finite jump and a third term appears, the product of the two changes, which vanishes when you change one thing at a time. Over a smooth change that product shrinks faster than either change does, which is why the textbook's two terms are exact for a process that runs continuously.

The second law arrived in chapter sixteen, in a laboratory in Canberra with a latex bead in water. Take the odds a settled arrangement assigns, call them the reference, and ask how far your own description sits from it. Under any process that leaves the reference alone, that distance never climbs.

The third law is the one popular accounts skip. Walther Nernst put it to the Göttingen Academy in December 1905: as a system is cooled toward absolute zero, its entropy approaches a fixed floor. The floor is set by how many arrangements the system has at its lowest energy. One such arrangement and the floor is zero. Many, and it is the logarithm of how many, and sits there down to the last fraction of a degree.

Ordinary ice does this. Each oxygen atom in ice has four hydrogens near it, two close and two further off, and there are many ways to satisfy that rule across a whole crystal without ever violating it locally, the same kind of frustration as chapter six's triangle of neighbors. Linus Pauling counted the arrangements in 1935 and got a floor of 0.805 calories per degree per mole. William Giauque and J. W. Stout measured the heat capacity of ice down to fifteen degrees above absolute zero and reported 0.82, give or take 0.05, in a paper of 1936. That is 3.4 joules per kelvin per mole of entropy that stays in a block of ice at the bottom of the temperature scale.

The other half of the third law is a prohibition. You cannot reach absolute zero in a finite number of steps, however good your refrigerator, because each step takes a fraction of what is left rather than a fixed amount. A sodium gas at the Massachusetts Institute of Technology was cooled in 2003 to 450 picokelvin, give or take 80, which is four hundred and fifty trillionths of a degree above a floor nobody reaches.

## One rule, read twice

Four laws, arrived at over eighty years by people working on engines, gases, chemical affinities and cold. Chapter nine gave us a way of following what two neighbors exchange and what they write down about it. To connect that accounting with a laboratory thermometer or a heat engine, we need to know both how much crosses and what happens to the available information. The following two readings give the conditions of the connection.

Read it first as a rule about descriptions. Jaynes's instruction from chapter nineteen applies unchanged: among all the descriptions consistent with what has actually been measured, take the one with the largest entropy, the one that adds nothing else. Apply that with one quantity held fixed, the average energy, and the answer is forced. The odds fall off exponentially with energy, cheap arrangements common and expensive ones rare, with a single multiplier in the exponent setting how fast the fall is. Chapter twenty-one ran into that exponential from the far side, in a two-outcome system whose flow came out as the energy divided by the temperature.

That multiplier is one over the temperature. The temperature arrives as a conversion rather than as a property of anything. Fix the average energy of a description and the least assumption you can make about the rest of it carries exactly one number. That number says how many joules the world charges for one yes-or-no question. A temperature is a count of joules per bit. At three hundred kelvin the count is 2.87 divided by ten to the twenty-first of them.

The zeroth law follows from the arithmetic of that exponential rather than from a habit of laboratories. Two systems that have settled with each other carry one multiplier between them, and equality of numbers is transitive, so a thermometer that matches the soup and matches the bath has established that the soup matches the bath. There is one condition on the thermometer: the instrument must have two arrangements of different energy. A thermometer whose two states cost the same reads the same number in a furnace and in liquid helium, because the temperature shows up only in the ratio of odds between two different energies. An instrument with one energy has no such ratio to offer.

Read the rule the second way, as a rule about transitions. A repair step is handed some things that neighbors have settled between them and some things nobody has settled. What should it do? The same instruction applies: change nothing you do not have to, and assume nothing you have not been given. Leave every settled quantity exactly as it stands, and redraw everything else from the reference, inside the set of arrangements that agree with what is settled.

That instruction picks out one map. Applying it twice does nothing that applying it once did not do, because the second application finds the same settled facts and the same reference. It leaves the reference where it is, since redrawing from the reference cannot move it. And it preserves the average of every quantity that can be read off the settled part, which is the first law in the form of chapter nine's conservation demand: a pair of total s becomes a pair of total s, so a repair keeps every total it touches. The heat and the work come off the same map. Shifting the energies of the arrangements without touching the settled odds is the work channel, redrawing the odds at fixed energies is the heat channel, and the cross term is what a step that does both at once picks up on the way through.

The full map settles everything unsettled in a single step. Local repair, working seam by seam, takes longer and keeps the same public record the whole way. The smallest exact case has eight states: one recorded bit held fixed, and two more bits redrawn from their odds given that record. The correlations between the two decay toward equilibrium, and the recorded bit never moves. Memory and relaxation run side by side in one machine.

Fair repair has another way to carry memory. Once every port holds one of two neighboring whole-number loads, fair repair can keep swapping those loads without changing their total, and the loads wander through every pattern equally often. Let each port record its load while these exchanges continue. On a fixed connected network, with the timing supplied, slowly relaxing patterns leave stronger correlations in a long record than quickly relaxing ones, and their strength follows from the repair rule and the prepared total. Averaged over a long watch, the record comes out Gaussian with no Gaussian noise put in at the ports: the central limit theorem that Claude Kipnis and S. R. S. Varadhan proved in 1986 for reversible processes, run on fair repair. The screen paper proves it under the name "Fair repair at rest." The length of the record and the scale at which it is read both matter. The theorem fixes no unit of time and no volume, and the correlations live in the loads.

Three of the four laws drop out of that map without further argument. Distance to the reference falls at every step and never climbs, which is the second law, the data-processing fact of chapter sixteen with the process named: repair is error correction, and running your description through an error-correcting step cannot carry it further from the truth.

Every schedule of repairs on chapter nine's twelve observers lands on the same arrangement, and things that land on one fixed point together are in equilibrium with each other, which is transitivity again, reached from the transition side this time instead of from the exponential, and with the thermometer taken out of it. And one repair step leaves every arrangement with some weight on it: the step redraws from a reference that gives everything a positive share, so a possibility that had a share before the step has one after it. Finitely many steps extinguish nothing, which is why the floor of the third law is approached and never arrived at.

Landauer's bill is a corollary of the same map rather than a separate discovery. A step whose entropy falls by some amount expels at least that amount divided by the same multiplier. Take the amount to be one bit and out comes the temperature times the logarithm of two, in joules, per bit.

The synthesis paper states the map and all four laws as one theorem, "Heat from repair," and the proof is checked in Lean. On the repair law one premise of that theorem holds conditionally, and the limits come first. The law's study of its complete journals takes as the reference the same pole draws with a fair answer returned at every exchange, and against that reference the law's own public records are the one description at least distance, for any positive weighting of views that includes a full journal ([the law's measurement study](https://github.com/FloatingPragma/observer-patch-holography/blob/main/model/candidate_laws/janus/MEASUREMENTS.md#a3-on-complete-journals)). The reference uses the law's own pole weighting, and with uniform poles in both the best description moves with it, so this reading of the second law gives no independent reason for the weighting. The same paper marks what the records leave to a calibration. A temperature needs a reference the records do not hold, such as a bath. Which energy and which temperature belong to the records is a calibration, of the same kind as a clock or a ruler. On the repair law no record calibrates work or heat, and that calibration is open research. Landauer's floor in joules is read against a laboratory's thermometer.

## A one-way loop that obeys the law

Chapter sixteen's detailed fluctuation relation leans on one extra condition: measured against the reference, the weight a step carries from one state to a second matches the weight it carries back. The condition has a name, **detailed balance**. The integral identity of that chapter does without it.

The second law does not need it. The cheapest way to see that is a machine with three states and a permanent circulation in it.

Label three states one, two and three. From each state, the rule is: stay where you are with probability one half, or step clockwise to the next state with probability one half. There is no counterclockwise move at all. Nothing in this machine can go from state two to state one except the long way through state three, which takes four steps on average.

Check what it does to the flat description that puts a third of the weight on each state. State one receives half of its own third, from staying, and half of state three's third, from the clockwise step. That is a third. So is every other state, by the same count. The flat description does not move, which makes it the reference.

Detailed balance fails outright. The traffic from state one to state two is a third of a half, one sixth per step. The traffic from state two to state one is zero, because that move does not exist. There is a current going around the loop that never dies down.

Watch the second law hold anyway. Start with all the weight on state one, a description sitting the logarithm of three away from the flat one, 1.585 bits. One step spreads it into halves on states one and two, and the distance falls to 0.585 bits. A second step gives a quarter, a half and a quarter, at 0.085 bits. A third step brings it to 0.024. The descent is exact, it never reverses, and it happens inside a machine with a one-way street in it.

Stationarity is what the second law asks for: that the reference be left alone. Detailed balance is a stronger and separate demand. The extra content it carries buys the detailed fluctuation relations of chapter sixteen and Lars Onsager's paired transport coefficients. A world could have the second law with none of those and this loop is what it would look like.

## The price of settling

Take a seam of chapter nine's repair whose ends disagree as far as they can, two units at one end and none at the other, and a description that does not say which end holds the two. It has two live arrangements, 2 and 0 or 0 and 2, and no fact distinguishing them: one bit of entropy, the logarithm of two. Repair the seam. Both ends hold 1. The description of the loads has one arrangement in it and its entropy is zero.

Settling a disagreement lowers the entropy of the loads. Every comparison that comes out resolved takes a description of the loads with two possibilities in it and hands back one, and read through the loads alone, repair forgets which way around they were. Chapter sixteen followed the forgotten bit. The repair writes down which pair came in and which went out, so the record keeps what the loads forget. Records only accumulate: a repair writes a fresh record and changes none written before it, and that is why every clock, a count of records, runs one way.

Nothing is violated by that. The second law is about the distance between a description and the reference. That distance is the quantity that never climbs. The bare entropy of a description is a different number. A settling process drives the entropy of the loads down by one bit each time it settles a bit. A rule that only ever lowers entropy carries none of the second law's content. That is why the three-state loop had to be scored on its distance from the flat description rather than on its entropy.

The bit has a price only where it is erased. Reset a memory in contact with a reservoir and the lost bit leaves as heat of at least the reservoir's temperature times the logarithm of two, with temperature in energy units. Copying the old readings somewhere first only postpones the cost, for Bennett's reason: the copy sits in a finite memory, and clearing that memory costs the same. The repair law takes the copying route. Chapter nine's fourth demand puts the distinction a repair removes into a journal, where nothing erases it, and at every exchange of the repair law both homes keep the two signs, the request and the decision, so a reversal is remembered on both sides of the seam. A kept bit is no erased one. The bill falls due wherever a finite memory is cleared, at the temperature of its surroundings: at three hundred kelvin, 2.87 divided by ten to the twenty-first joules for every bit, and a colder world pays less.

## Five instruments, one quantity

The same number has been read off five different instruments by five sets of people who did not know they were measuring the same thing.

An engine reads it as the heat it took in divided by the temperature it took it at. That ratio is what Carnot's ceiling is a statement about. A gas reads it as Boltzmann's count of the arrangements a coarse description fails to distinguish. A memory reads it as Shannon's count of the questions it takes to identify what is stored, and Landauer's price per question. A horizon reads it as an area, in square meters, the strangest of the five. And a public record reads it as what a settled disagreement moved out of the working values and into the journal, the one this world is built out of.

Every record a finite memory clears is paid for in heat, at the temperature of whatever clears it, and every record has to be kept somewhere. An observer reads its ball of space off a surface, its own patch of the screen, so whatever the ball holds has to fit on that surface. Ask how many records a region of space can hold, and the answer comes back in square meters. Chapter twenty-four counts that memory, and chapter twenty-nine counts it for the largest region an observer has.
