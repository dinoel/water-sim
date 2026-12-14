# Water simulator

A two-dimensional liquid, seen from the side. Water pours from a tap, you draw walls
with the mouse — the water fills up, spills over, breaks into a jet and foams.

It opens by double-clicking `index.html`, with no server and no build step.
A browser with WebGL2 is needed; if there is none, a simplified canvas 2D mode kicks in.

The multi-threaded mode needs a server (see below):

```bash
python serve.py
```

### Time speed

The **Time speed** slider controls the time of the whole scene, not just the speed of
the particles. At `0.25×` the water, the tap, the foam, the spray and the render
animation all run four times slower.

Slow motion works the way it does in a camera: the same event is filmed at a higher
frame rate. **The step shrinks with the slider** — at `0.5×` the solver runs on `1/120`
of model time, at `0.25×` on `1/240`, down to a floor of `1/300` — so every drawn frame
is a state the solver actually computed rather than one interpolated from it. Model
time is resolved four or five times more finely, and it costs nothing: it is still
about 60 steps per second of wall time, each simply covering less model time.

This replaced an earlier scheme that kept the step at `1/60` and extrapolated the
in-between frames ballistically from particle velocities. At `0.25×` that meant three
frames out of four were a guess that ignored the walls and the density constraint, and
the fourth snapped the water back onto the real solution — the slower you went, the
worse it jumped.

Two things had to be fixed to make a shorter step mean the same physics:

**Rate terms have to scale with the step.** XSPH viscosity and wall friction are
per-step blends of the velocity, carrying no `dt` of their own. That is invisible while
the step is always `1/60`, but applying the same blend more often per second of model
time turns water into molasses: over 2 s of a dam break the mean kinetic energy fell
from 3.53 at `1/60` to 0.37 at `1/480`. Both are now treated as the decay rates they
are — what survives `n` steps is `(1 − k)ⁿ` — which is exactly the old number at `1/60`
and correct at every other step size.

**The projection budget has to be held per second of model time.** What must stay
constant is not the number of substeps and iterations per *step* but the number of
density projections per second of *model* time — each one nudges positions and bleeds a
little energy, so running the tuned nine of them on a step covering a quarter of the
model time means four times the dissipation. The default `1/60 × 3 × 3` sets the
budget at 540 projections per model second, and the step schedule now spends to it.
Substeps go first, since they exist only to keep the inner step near `1/180` and a
short step has nothing left to split; iterations take the remainder but never fall
below two.

Measured on a shear that starts at a contrast of 3 m/s, as the fraction surviving 0.4 s
of model time relative to the default:

| step | substeps | iterations | projections / model s | shear kept |
|---|---|---|---|---|
| `1/60` | 3 | 3 | 540 | 1.00 (reference) |
| `1/240` | 1 | 2 | 480 | 1.00 |
| `1/300` | 1 | 2 | 600 | 0.96 |
| `1/240` | 1 | 3 | 720 | 0.97 |
| `1/400` | 1 | 2 | 800 | 0.86 |
| `1/600` | 1 | 3 | 1800 | **0.41** — fixed counts, the old behaviour |

Hence the step is floored at `1/300` (0.2×). Below that the slider keeps the step and
takes one every second or third frame instead. That is not a compromise on smoothness:
at 0.05× the water advances `1/300` s of model time between solved states, which at
160 px/m is about half a pixel — far below what the eye can resolve as a step.

Dropping to a single iteration would buy more room, and it was rejected: the projection
comes out under-converged and the water turns springy rather than viscous, with peak
velocities half again as high and compression trebled. That is the opposite failure and
the uglier one.

## Physics

The core is **Position Based Fluids** (Macklin & Müller, SIGGRAPH 2013). The particles
first move freely under the forces, and then their positions are projected onto a
constant-density constraint. Incompressibility is obtained without a stiff limit on the
time step, unlike in classical WCSPH.

What is computed on top of that:

| Phenomenon | How | What it gives on screen |
|---|---|---|
| Incompressibility | projection of the constraint `C = ρ/ρ₀ − 1`, Poly6/Spiky kernels in **two-dimensional** normalisation | the water holds its volume, levels in communicating vessels even out |
| Clumping | artificial pressure `s_corr` | particles do not gather into chains |
| Viscosity | XSPH | the jet does not crumble into dust |
| Small eddies | vorticity confinement (Fedkiw) | swirls are not damped numerically |
| Surface tension | cohesion + the curvature term (Akinci) | droplets, meniscus, a "thick" jet |
| Wetting | adhesion to a wall via the SDF | the water runs down a wall instead of tearing away |
| Walls | a distance field + a boundary density term | the water neither sticks to nor bounces off the walls |
| Foam, spray, bubbles | the trapped-air criterion (Ihmsen, 2012) | the type of a particle is decided by how much water surrounds it |
| Flight of spray | quadratic air drag, inversely proportional to droplet size | small droplets settle by the splash, large ones fly far |

### Three things that had to be calibrated rather than guessed

**The equilibrium density ρ₀** is not hardcoded but measured at start-up as a sum of the
kernel over ideal hexagonal packing with spacing `dp`. So the particle size and the
kernel radius can be changed freely — the constants agree with each other by themselves.

**The density at a wall.** There is no liquid behind a wall, and the kernel of a
near-wall particle is cut off. The fraction cut off is computed as a numerical integral
of the kernel over the half-plane (the table is built at initialisation), so the
pressure at the boundary is physically correct.

**The near-wall offset.** At what distance from a wall the equilibrium layer of water
lies is solved numerically: we look for the `d` at which the sum of "real neighbours +
the boundary term" equals exactly ρ₀. An offset taken by eye gave every near-wall
particle a systematic density error, the solver kept "correcting" it and pumped the
water full of energy — the water boiled.

### Communicating vessels and head

An equal level is the condition of **hydrostatic** equilibrium, when the inflow is off
and the flow has died down. If the tap pours into one beaker, the levels have every
right to differ: the pressure difference `ρgΔh` is exactly what pushes the water through
the narrow pipe and covers the head losses on viscosity and on the walls.

### Why pouring used to explode

The pour tool fills the nodes of one global hexagonal lattice and asks
`hasParticleNear` before filling each, so that a repeated stroke can only add water
where there is none. But that question was answered from the neighbour grid, and the
grid is only rebuilt by a physics step. The tool runs once per frame, and a frame does
not always carry a step — so the second pour between two steps was blind to what the
first had just added and stacked another particle on the very same node.

Coincident particles are an infinite density, and the next projection threw them
apart: the water shot upwards instead of falling. It got worse the more frames there
were per step, which is why it showed up in slow motion. Pouring four times between two
steps produced 15 527 coincident pairs, 2.7 times the intended amount of water, and
peak velocities of 28.6 m/s against 10.2.

`hasParticleNear` now also scans the particles added since the last sort — one pour
long, so it costs nothing — and pouring is idempotent within a frame again: four pours
between two steps give exactly what one gives. A test holds it there.

## Liquids

It is not only water that gets poured. Every liquid changes both the physics and the look:

| | density, kg/m³ | viscosity, Pa·s | tension, N/m | contact angle |
|---|---|---|---|---|
| Water | 998 | 0.0010 | 0.072 | ~20°, wets |
| Oil | 915 | 0.0800 | 0.032 | ~10°, wets strongly |
| Beer | 1010 | 0.0018 | 0.045 | ~25° |
| Mercury | 13534 | 0.0015 | 0.486 | ~140°, does **not** wet |

Everything else follows from this on its own: oil floats up and flows lazily; mercury
drops straight through water, gathers into beads (its tension is 6.7 times that of
water) and gives a convex meniscus, because its adhesion to a wall is **negative**; beer
is almost water in density and therefore mixes with it, while its foam lives for seconds
rather than fractions of one.

Mercury is also drawn differently: it is not transparent at all, it is a mirror with a
reflectivity of 0.73 and a narrow sharp highlight. The other three are transparent, each
with its own absorption coefficients, hence the turquoise, the olive and the amber with
no colour fill at all.

### Wetting and the meniscus

Wetting is the force of the **contact line**, not a pressing against the wall. The first
version pulled a particle along the normal to the wall; the normal is perpendicular to it
and cannot lift the water, and the constraint immediately returns the particle to the
equilibrium offset. Measurement showed exactly that: the meniscus did not depend on the
slider at all — 1.00 gave −14 mm, 0.00 gave −11 mm, −0.40 gave −13 mm. The slider was
decoration.

Now the force is directed **along** the wall and applied only where the free surface
meets it. The sign is taken from the coefficient: water and oil creep upwards, mercury
with its contact angle of 140° retreats downwards and gives a convex meniscus.

Two traps, both found by measurement:

**The weight has to be a bell in the density.** At first it was "the fewer the
neighbours, the stronger" — that is, the higher the film had climbed, the harder it was
pulled further. The feedback is positive: below the threshold nothing moved at all, and
above it the water crawled up the wall for 2.5 metres, the whole height of the vessel.
The bell leaves the force right at the contact line, a film that has risen falls out of
it, and the climb stops on its own.

**The force must not exceed gravity.** Otherwise there is no equilibrium in principle.
The limiter sits at 0.92g, and the test demands that the meniscus does not run away over
40 seconds.

An honest caveat about scale: a real water meniscus is about 3 mm, which is half a pixel
at 160 px/m, whereas one particle here is 45 mm. A visible meniscus for water at such a
resolution is unattainable, and this is not a shortcoming but the limit of the
discretisation: to lift the water noticeably the force would have to be made larger than
gravity — and then, as shown above, no equilibrium exists. For mercury the effect is
clearly visible (−71 mm, a dozen pixels), because its contact angle really is extreme.

And one more thing: the combination "wetting at maximum, tension at minimum" is the one
setting in which a meniscus cannot arise at all. It is surface tension that holds the
shape of a meniscus; without it there is nothing to hold it with.

### How the stratification comes about

The density constraint holds a **uniform particle spacing** and knows nothing about mass.
So the weight is introduced as a multiplier on gravity: a heavy liquid is pulled down
harder than the pressure of its surroundings supports it — and it sinks.

Two things here are not obvious, and both were found by checks.

**A local Archimedes force does not work.** The first version computed the honest formula
`a = g·(ρ_surroundings/ρ_particle − 1)` over the neighbours. The numbers are right, but
the force arises only at an interface: inside a drop the neighbours are its own, and it
cancels. A drop of oil of radius 28 cm got 0.07 m/s² on average instead of 0.9 and did
not float up at all. A multiplier on gravity acts on the whole volume at once.

**The reference is the median, not the mean.** Mercury is 13.6 times heavier than water
and on its own drags the mean so far that oil and water both turn out five times lighter
than the reference, both hit the limiter and become indistinguishable: the layers settle
in a random order. The median is insensitive to outliers. It also gives an important
property: one liquid on its own gets exactly `g` at any density, and pure mercury does
not slosh as though on a planet with four times the gravity. The test demands this
**bit for bit**.

**Immiscibility** is not a separate mechanism: like holds on to like with six times the
tension it holds on to the other, exactly as interfacial tension is lower than the
tension of each liquid.

An honest caveat: the difference in weights is amplified fourfold and bounded. For a drop
of oil in water the theory gives a rise speed of ~0.34 m/s (Atwood number 0.043), that is,
stratification within seconds; the scheme, with a linear difference, gave 3 cm in 15
seconds — numerical dissipation strangles the rise by roughly a factor of a hundred. It
has been checked that the viscosity is not to blame: lowering it tenfold speeds the rise
up only twofold. The coefficient compensates for the damping so that the **outcome** is
physically correct. The signs and the order of the densities stay the real ones.

### Checking against experiment

The dam break is the canonical test on which SPH solvers are checked. A column of water
of width L and height 2L collapses under its own weight; in the dimensionless coordinates
`T = t·√(2g/L)`, `Z = x_front/L` the published experiment (Koshizuka & Oka, 1996) gives
Z ≈ 1.5 / 2.5 / 3.6 at T = 1 / 2 / 3.

The solver hits these values with an error of **6–8 %**, and — what matters more — the
error **falls as the grid is refined** (7.8 % → 6.2 % → 5.1 %). That is the mark of a
converging solution rather than of well-chosen coefficients. The check is part of the
tests.

### Why the surface tension is large

A free jet accelerates, and since water is incompressible its cross-section is bound to
fall as 1/v. PBF with negative pressure forbidden has no such mechanism: a stretched jet
cannot draw itself together and, instead of narrowing, simply thins out — at a tension of
0.4 the density in the jet fell to **0.28 of ρ₀**, and the jet spread apart as a cloud.

The obvious cure — allowing the liquid to pull on itself — was tried and rejected: at any
noticeable tension limit the free surface starts sticking together (the minimum distance
between neighbours falls to 0.01·dp, and a column of water throws out hundreds of
particles). Strengthening the artificial pressure, which in theory should protect against
exactly this, only makes it worse.

Something else works, and it is physically the very reason a jet holds together —
**surface tension**. At a coefficient of 5 the jet holds ρ ≈ 0.9 and narrows, and the
pool does not suffer from it at all: the flatness of the surface and the drift do not
change, while a droplet in weightlessness becomes round (elongation 1.74 → 1.13), as it
should. The dam break is indifferent to the tension — the front matches the experiment at
any value of it.

### The stability threshold

Fewer than about 9 projections per frame and a deep column of water does not converge and
starts throwing particles upwards. The threshold is sharp: 3 substeps × 3 iterations hold,
2 × 3 fall apart. Substeps matter more than iterations here. Hence the default
`substeps = 3, iterations = 3`.

The position correction is bounded from above (0.35·dp per iteration): without this a
strong impact pushed a particle through a thin wall past its middle, and it was thrown out
on the other side.

## Fire

Select **Fryer** to start with a heated vat of oil at 360 °C. The tap closes and
the **Torch** tool (`6`) is selected. Hold the left mouse button just above the
oil so the blue cone reaches it. The reading next to the cursor shows the local
surface temperature and turns amber around 315 °C. This is the oil's approximate
flash point. Whether a flame survives after you release the button depends on
how much heat the oil has stored and how much the flame returns to it.

### The liquid

In `js/fire.js`, four layers 0.2 to 5.4 mm thick represent the skin of a particle.
They conduct heat into the bulk and exchange heat with the gas by convection and
radiation. When a particle goes under, the heat of its skin returns to its body.
The oil's vapour pressure curve is fitted to about 45 g/m³ at the flash point.
Evaporation, gas buoyancy and oil fog use the same 100 g/mol surrogate for the
decomposition products. Above 673 K, surplus heat goes into decomposition.

Surface tension falls with temperature. The resulting Marangoni stress moves
surface oil toward cooler neighbours. The model also exchanges heat between the
top two layers of neighbouring particles to represent thin-film circulation.
The orange strip under the Fryer marks a thermostatic plate. It heats the bottom
row of oil and the model mixes heat through the bulk.

Water in contact with sufficiently hot oil can boil below the surface. The oil
supplies the energy to heat and vaporise a thin film of water. Its mass leaves as
steam and a fraction of the expansion work lifts the oil above the contact.
This approximates a burst below the particle scale. Individual steam bubbles and
pressure waves inside the liquid are unresolved.

### The air

`js/gas.js` runs on WebGL2. The 320 × 180 grid has 2.5 cm cells and an open top.

- A staggered (MAC) grid stores velocities on faces and pressure at centres.
  Buoyancy, drag, confinement and the torch drive the flow. A weighted Jacobi
  solve projects it toward the expansion required by the ideal-gas law.
- Each cell computes outgoing face fluxes once. Adjacent cells use the same
  fluxes for density, sensible heat, fuel, oxygen, soot and steam. The donor
  limits the exported mass in fast jets. Moving solids displace gas to open
  neighbours and hold trapped pockets until they open.
- Fuel burns where the gas is hot enough and oxygen is available. Cracking can
  produce soot in oxygen-poor gas. Oxidation releases the energy retained by soot.
  The status line reports sampled chemical heat release in kW per metre of depth.
- Sixteen rays per radiation cell estimate how much energy returns to the gas
  and liquid. The GPU updates this every simulated frame. A fenced readback
  supplies the liquid at most every other frame.

### Reproducing the checks

Open [test/gas.html](test/gas.html) in a WebGL2 browser to test a sealed chamber
with a moving obstacle, a heavy vapour layer at the floor, both graphics modes
and feedback. In Chromium with SwiftShader the relative fuel mass error was
below 10⁻⁶ after 360 substeps. The closed test isolates transport. Opening the top,
injecting fuel, condensation and reactions change the inventory in a live scene.

Open [the calibration run](test/gas.html?calibrate) to include an eight-second
line fire with a fixed feed of 8 g/s per metre over 25 cm. The test averages
seconds 2–8, after ignition. Results vary with the GPU and turbulent flow.

| Quantity | Chromium, SwiftShader | Reference |
|---|---:|---:|
| Chemical power per metre | 266 kW/m | 296 kW/m available |
| Net radiative loss / chemical power | 36.4% | 30–40% target |
| Net soot / fuel supplied | 0.063 kg/kg | about 0.072 kg/kg |
| Mean luminous height | 1.24 m | 1.45 m |

Adding the chemical energy in unburnt fuel and soot to the heat released
accounts for 99.72% of the feed energy in this run. The calculation includes
both the change in stored mass and what passed through the open top.

Height uses the highest sooty cell above 800 K as a visible-tip proxy. The
[line-fire correlation](https://researchers-admin.westernsydney.edu.au/ws/portalfiles/portal/94865417/uws_58465.pdf#page=36)
gives 0.035 Q′^(2/3) metres for Q′ in kW/m. The Fryer opening is 45 cm wide
to leave headroom for a line flame. Larger user-built fires can reach the top.
The soot comparison uses the mean specific extinction area and mass extinction
coefficient for corn oil in [NIST TN 2133](https://doi.org/10.6028/NIST.TN.2133)
(0.63 m²/g divided by 8.7 m²/g). The experiments used round pans and a different
oil. These are scale checks for the fitted mixing, drag, radiation and soot
parameters. This 2D model is intended for visual simulation.

Both graphics modes filter gas samples with their obstacle coverage and compress
the luminous range of hot soot. Pretty clips the gas against the smooth liquid
field and suppresses heat shimmer near obstacles. Simple uses the particle
coverage on the gas grid and maps the flame directly to screen colours.

## The render

**Simple** is the default for weaker graphics cards. It draws a plain background,
walls from the SDF and coloured circles for the particles. It skips liquid optics,
foam and bloom. **Pretty** switches on the full pipeline below. You can switch
modes without restarting the simulation.

The particles are not drawn as circles. The passes:

1. **the scene** — the background and the walls, shaded straight from the SDF;
2. **splat** — the particles are smeared with gaussians into a float buffer: R the
   density, GB the velocity, A the foaminess; into a second buffer, the liquid shares.
   Both are at half the screen resolution (see Performance);
3. **the blur** of both fields — under it the jitter of the particles disappears;
4. **"how much liquid is above"** — for depth darkening;
5. **the composite** — the isolevel gives the coverage, the pseudo-height `√(D−T)` gives
   the normal, then refraction of the background with dispersion, transport of light,
   Fresnel reflection, the highlight, the foam and the caustics. Written into an HDR
   buffer;
6. **spray, foam, bubbles** — as sprites into the same buffer;
7. **the halo** — whatever is brighter than the threshold is blurred at a quarter
   resolution;
8. **the merge** — the ACES film curve, gamma, vignette, grain.

### The light comes from behind the tank

The source is a diffuser **behind** the scene, shining into the camera. That is how
liquids are shot, and here it is physically convenient too: the light goes through the
body, and the Beer-Lambert law works at full strength. The colour of the water is born of
absorption on the way to the viewer rather than of tinting — red dies out twenty times
faster than blue, and the body against the light goes turquoise by itself.

Everything else follows from this arrangement:

- the scattering in the body is fed by that same panel — the already refracted sample of
  the background is taken, so a stone covering the panel covers the backlight too;
- the reflection has almost nothing to show: the room in front of the tank is dark, and
  the environment is subdued. The interest rests on the light coming through, not on the
  highlights;
- the stone is mostly a silhouette. So that it does not become a flat black cut-out, it is
  given a weak fill from the camera side and a rim light: the panel is wider than the
  stone, and its light comes onto the edge from behind.

A lattice of glazing bars is drawn on the panel. Without a pattern the refraction would
not be visible — there would be nothing to distort.

It was here too that a bug in the dispersion came to light: the green channel was taken
blurred while red and blue were sharp. On an even background this did not read, but on the
contrasty lattice it gave a poisonous green fringe along every line. Now all three
channels are taken the same way, and only the offsets differ — about 1%, as the difference
in the refractive index of water between red and violet is.

### Two bugs that are visible only against the light

**A thread along the shoreline.** The pseudo-height is the root of the density field, and
the derivative of a root goes to infinity at the rim. Exactly along the edge of the water
the normal turned over abruptly, somewhere it was bound to coincide with the direction to
the source and catch a full mirror: a cutting white thread ran along the whole contour,
and the halo smeared it as well. Measurement showed 2.46 against 0.44 in the same pixels
with the highlight switched off — that is, the highlight gave a fivefold spike. The tilt
of the normal is now limited to 69° to the viewer: in real water the rim curls over
smoothly, on the scale of the meniscus, not as a discontinuity.

**A shadow that cannot exist.** The panel darkened around a stone by the distance to the
body — the same in all directions, upwards included, and dark patches hung above the
stones. The darkening was left over from the earlier arrangement with a lamp in front. The
light source is now the panel itself, and it is BEHIND the stone: between the stone and
the viewer there is no surface for a shadow to fall on. An object lit from behind gives a
clean silhouette, and the transition is handled by the rim light on the edge.

### Light is computed in linear units

This is not cosmetics but a condition of correctness. The Beer-Lambert law, scattering and
Fresnel are laws about a flow of energy; in gamma-encoded numbers they are simply wrong.
So the background is handed over in linear light, all the physics of light runs on top of
it, and only at the very end is the frame returned to gamma.

The move to linear light immediately exposed two bugs that were invisible in gamma:

- **The foam glowed.** Its colour of 0.95 was set as "almost white", but in linear units
  water has a brightness of 0.03, and the foam turned out thirty times brighter. Any flow
  turned into a solid white patch. Foam is not a light source: it is now an albedo
  multiplied by the illumination of the scene. The same for spray and bubbles.
- **Scattering in the body drowned everything.** The internal backlight of the water stood
  at 1.25 against a background of the order of 0.1 — the water came out milky.

And one purely numerical bug: converting the background to linear light through
`pow(colour, 2.2)` gave a **NaN**, because the shading takes the colour of the stone a
touch below zero, and a negative number to a fractional power is undefined. One such pixel
was blurred in the halo pass and tore the frame with black blobs.

### What makes the picture look like a photograph

**The film curve.** Highlights used to simply hit one and look like a flat white patch —
the chief mark of "rendered". ACES brings them to white smoothly.

**The halo.** The threshold was picked by measurement rather than by eye: at 1.0 nothing
in the frame turned out to be brighter than it and the glow never switched on at all.

**A point light with falloff.** The background used to be a uniform fill with a light
patch. Now it is a lamp with a quadratic falloff; the softening term in the denominator is
not a fudge but the size of the lamp: a point source has an infinity at its own point. The
numbers were chosen for a fourfold brightness difference between the lamp and the far
corner.

**Capillary ripple.** Smooth water does not exist, and it is exactly the fine ripple that
gives the fractional shimmer by which the eye recognises a liquid. Two scales of noise,
carried by the velocity field — the ripple lives on the flow rather than shimmering in
place. The noise is read from a table baked once at start (see Performance), and it is
carried the way flow maps do it: two layers half a second apart, each shifted by the
flow for at most a second and then restarted where its weight is zero. The shift used to
be `velocity × clock`, which grows without end: after a minute a change of a few cm/s
between two frames moved the pattern by whole cells, and the ripple on moving water
turned into per-pixel speckle that crawled. Measured on the same particles at different
clock readings, the water pixels that jump by more than 16 levels between two frames
went from 0.85 % at 3 s to 1.34 % at 5 min (0.34 % with the ripple off); now they stay at
0.5–0.7 %.

**There is something to reflect.** Water has almost no colour of its own and lives by
showing what is around it, so instead of a gradient the reflection holds a rough "room":
a floor, a ceiling, a strip of window and two lamps.

### Why a falling jet is stretched

The blobs are stretched along the velocity, and this is not embellishment. The tap emits
rows of particles every equal **path**, so under acceleration the rows spread apart: over
a fall of 3.5 m the distance between them grows from 6 to 25 pixels. The density field
falls below the isolevel, and the jet simply stops being drawn — in the first version it
was invisible. Stretching a blob by exactly the same factor as the rows have spread puts
the field back; the amplitude must not be damped while doing so, or the compensation is
incomplete. Below 1.5 m/s there is no stretching at all, so that calm water does not swell
up on screen.

The splat constants are defined in JS and substituted into the text of the shader, so the
test in node computes the field by exactly the same formulas the GPU sums it with.

The colour of the water is not set by paint. What is set are the real absorption
coefficients of water (0.45 / 0.075 / 0.025 1/m): red dies out almost twenty times faster
than blue — hence the turquoise at depth. For the same reason the background is made lit:
transparent water against a black background physically ought to be black.

## Controls

| | |
|---|---|
| `1`…`6` | wall, eraser, water, tap, push, torch |
| right button | erase |
| `Space` | pause |
| `C` / `X` | drain the water / erase the walls |
| `F` | tap on-off |
| `[` `]` | brush size |
| `H` | hide the interface |

All the parameters — of the physics, the tap and the look of the water — are changed with
the sliders on the fly.

## Tests

```bash
node test/test.js       # 90 checks of the physics, the heat and the render
node test/parallel.js   # multi-threading: a bit-for-bit match with a single thread
node test/bench.js      # a breakdown of the step by parts
```

The number of steps and the density in the multi-threaded test are set by environment
variables: `STEPS=500 DP=0.026 node test/parallel.js`.

90 checks without a browser: normalisation of the kernels, the boundary integral, the
measured ρ₀, stratification of the liquids (oil floats up, mercury sinks, beer and water
do not separate, three layers settle by density),
the SDF and the normals, hydrostatics (water at rest neither flows nor compresses with
depth), communicating vessels,
the absence of shooting through a thin wall, pouring twice between two steps adding no
coincident particles, filling a tank with the
tap to the brim, drawing a wall straight over the water, the connectedness and visibility
of a jet under acceleration up to 10 m/s at all three quality levels, convergence to the
Koshizuka & Oka experiment, slow motion damping the water no differently from ordinary
playback, the liquid side of fire (the flash point under a blowtorch, the burning rate of
oil, water that steams instead of burning, heat that stays with its particle through
sorting), and a performance watchdog.

## Performance

```bash
node test/bench.js
```

Of the order of 2.5–3 µs per particle per frame; ~4000–4700 particles fit into a 12 ms
physics budget. The scaling is linear in the number of particles. Only numbers from the
same run are worth comparing: the load on the machine changes the absolute values by a
factor of one and a half to two, which is why the benchmark takes the minimum over the
rounds.

Where the time goes (per frame, 3 substeps × 3 iterations):

| | share |
|---|---|
| 9 solver iterations (density + position correction) | ~65 % |
| neighbour search, sorting, boundary ×3 | ~18 % |
| vorticity, viscosity, tension, foam | ~17 % |

What gave the speed-up (about a third in total):

- **neighbour search over half the neighbourhood** — a pair i-j is checked once: half
  as many distance computations;
- **the particles are physically reordered** by grid cells every frame, so that neighbours
  lie next to each other in memory;
- **caching the gradient between the two passes of an iteration** — the positions do not
  change within an iteration, so the second pass does not recompute the root and the
  kernel;
- **merging four passes** of the second order forces into two: they walked the same
  neighbour lists and computed the same distances;
- **the boundary only for near-wall particles** — in an open pool that is a few per cent
  of the total.

A second round took the single-threaded step another **1.36×** (1.30× at 8 500
particles), measured as A/B against the previous commit in one process, alternating
rounds — on a machine whose load moved absolute times two- to threefold between runs:

- **Every pair once, all the way through.** The search found each pair once but wrote
  it into both lists, so every later pass still computed every pair twice — the root,
  the kernel and the division, once from each end. The single-threaded passes now run
  over half lists and add a pair's contribution to both particles. That alone gave only
  15–40 % per pass instead of the expected half: the writes to the far end ate the
  saving. Laying the sums of a particle side by side in one array — one cache line at
  the far end instead of four — took another 22 % off the density pass. The
  multi-threaded step cannot do this (a thread may write only into its own particles)
  and keeps full lists.
- **The collision march skips what the field proves clear.** Every particle faster than
  4.5 m/s marched up to 24 samples of the wall field, even in open water: 0.7 ms a
  substep at 6 000 particles, as much as a whole density pass. A sample at distance d
  proves everything within (d − r)/1.5 clear, so those samples are skipped. The march
  stops at exactly the same sample as before — on 200 000 random fast segments not one
  end point differs — at a third of the cost.
- **The forces reuse the pair geometry.** Their first pass leaves the distance and the
  Spiky coefficient of every pair for the second, which no longer takes a root of its own.
- **Per-material constants** — the air damping, the weight multiplier, the foam decay —
  are taken once per step instead of an `exp` per particle per substep.

The half-list step and the per-thread step agree bit for bit after a step from the same
state: the sums run in doubles in a different order, and the float storage absorbs the
difference. Against the old code the state after a few seconds of a dam break differs,
but only within the chaotic spread — in the old code alone, moving one particle by a
micrometre moves the mean kinetic energy 2.5 s later anywhere between 1.04 and 1.22.

The multi-threaded step gains only a few per cent from this round: of the four, only the
collision march and the forces cache apply to it.

### The render on the GPU

The stats line shows `gpu … ms` — what the card spent on the frame, read back from
timer queries a few frames late, so that asking does not stall it. Per pass it is in the
console: `app.renderer.timer.ms`. Each pass has its own query: one query around the
whole frame returned 0.12 ms on an Iris Xe under ANGLE for a frame that took 5.3.

Measured on that Iris Xe, 5 400 particles at medium quality, the old and the new
renderer drawing the same frames in one process, alternating:

| pass | before, ms | after, ms |
|---|---|---|
| splat | 3.17 | 1.17 |
| blur | 1.25 | 0.21 |
| how much is above | 0.57 | 0.09 |
| composite | 1.06 | 0.59 |
| spray, halo, merge | 0.37 | 0.36 |
| **frame** | **6.47** | **2.45** |

At high quality (8 500 particles) 6.2 → 2.7 ms. What gave it:

- **The density field at half resolution.** Every particle is a blob 53 px across,
  blended into two half-float buffers: 11 million read-modify-writes a frame, and the
  blur read them all again. The blob is a gaussian of σ ≈ 9 px and the blur adds 2, so
  a 2-pixel texel still samples it four times per σ; the composite reads it back
  bilinearly, and the normal and the caustics take their differences 1.25 texels wide as
  before, with the gains rescaled. Against the full-resolution field the frame differs
  by at most 18 levels of 255, along the rim of the water; 99 % of the water pixels
  differ by 7 or less. The blur is the same σ = 2 px, now a 1-4-6-4-1 binomial; the "how
  much is above" pass reads the smaller field and got six times cheaper on its own.
- **A noise table instead of noise in place.** The ripple evaluated eight fbm per water
  pixel — 160 `sin`. The same value noise is now baked once into a tileable 512² texture
  with mipmaps, and the ripple and the foam read it eight times. At its finest octaves
  the old noise had a lattice smaller than a pixel: that was not ripple but per-pixel
  noise; the mipmaps filter it out exactly where it is too fine. An integer hash
  computed in place was tried first: with fewer hashes than the `sin` version the
  composite still got slower on this card (1.2 → 2.1 ms) — its 32-bit integer
  multiplies are slow.

What is left of the splat is the ordering of overlapping fragments: some forty blobs
cover each texel of the field. Measured and ruled out: the fragment shader (a constant
output costs the same), the blending (off: the same), the second buffer (dropped: the
same), the upload of the particles (skipped: the same) and the per-instance cost
(empty quads: 0.06 ms).

### Tried and rejected in the physics

Replacing the Spiky gradient with the Poly6 gradient removes
the root and the division from the hot loop and gives 21 % of speed, but the particles
stick together into coincident pairs (a minimum distance of 0.02·dp) and a column of water
falls apart. The reason is common to all kernels of this kind: a gradient of the form "a
polynomial in r² multiplied by r_vec" vanishes as r→0, and there is simply no repulsion at
small distances.

Cutting the iterations is out of the question too: 3×2 instead of 3×3 saves 22 %, but the
drift of standing water grows from 1.4 to 19 mm/s, and the compression at the bottom
doubles.

## Multi-threading

```bash
python serve.py          # then http://localhost:8000
```

The server is needed not "to serve files" but for the sake of two headers: the threads
share data through a `SharedArrayBuffer`, and the browser only hands one out to an
isolated origin (COOP/COEP). A file opened by double-clicking cannot have them — there the
simulator simply runs on a single thread.

### How it works

The threads are equal and run the same code, having split the particles into contiguous
ranges of indices; between the phases stands a barrier on `Atomics`.
This is possible because every phase writes **only** into the cells of its own particles.
A barrier is placed where a phase reads what belongs to others and the next one writes it —
for example, between the position correction (which reads the positions of others) and its
application (which changes those positions).

The main thread does not compute physics at all. It hands out the "step" command and
draws from a snapshot of the previous state — the solve and the drawing go on at once, and
the interface does not freeze even when the physics cannot keep up.

**The check is a bit-for-bit match.** `node test/parallel.js` runs the same scene on 1, 2,
4, 6 and 8 threads and demands that the positions match exactly, to the last bit. Any race
or write outside its own range immediately drives the results apart — a liquid is chaotic,
and one wrong digit in the lowest place grows to metres over a hundred steps.

### What turned out to matter

**The arrays must not be swapped by reference.** Sorting the particles by cells swapped
`px` and its double buffer: free instead of copying. But the data is shared, while the
references belong to each thread. Let the main thread take even one step by itself — and
it does, while the worker pool is coming up — and its references drift apart from those of
the workers: some write into one buffer, others read from another.

The insidious part is that this breaks **every other time**: there are several permutations
per step, their parity decides everything, and how many frames the workers take to start is
a matter of luck. From the outside it looked as though the water, after a while, began to
flow sideways instead of downwards. Now the result of a permutation is always copied into
place (a few microseconds), and the tests check both the invariant itself ("not a single
array was substituted") and the transition "computed alone → the workers joined" with an
odd number of warm-up steps.

**The waiting at a barrier matters more than the barrier itself.** The first version spun
in a loop reading the shared cell back to back: the cache line was driven between the cores
without pause, and it was exactly the threads that were still computing that slowed down —
the total work grew threefold with the number of threads. If, on the other hand, you fall
asleep at once, you pay with a wake-up through the OS kernel, and there are several dozen
barriers per frame. Only the middle way works: rare checks of the shared cell, separated by
a growing local pause.

**The cores are unequal.** On modern mobile processors some threads land on the
"efficiency" cores. With an equal split of the particles everyone waits for the slowest, so
the shares are recomputed every frame from the actual speed of the threads.
The split does not affect the result — the computation of each particle does not depend on
it.

### How much this gives

Honestly: **less than one would like, and it depends very much on the machine.**

In node on 16 thousand particles the speed-up is 2–3.5× (best on 4 threads).
In a browser on a laptop Core i7 with hybrid cores — on 9000 particles,
41 → 49 physics steps per second. The computation splits almost perfectly (each of the 4
threads spends ~8 ms where one spent 24), but the remainder is eaten by the barriers: there
are several dozen per frame, and at each one somebody waits for somebody. More than 3–4
threads only makes it worse.

What is an unambiguous win, though, is the responsiveness: on 9000 particles it was
**18 fps and became 60**, because the physics no longer blocks the drawing and the mouse.
The number of threads is exposed in the interface: the optimum depends on the processor.

To get a real many-fold speed-up a different cut of the problem is needed — a split by
regions of space with an exchange of edges instead of dozens of shared barriers per frame.
That is already a separate solver.

## The load governor

The application watches its own budget: on overload the tap is paused. The governor never
touches water that has already been poured — there are drain buttons for that.
The particle size is changed with the quality switch (it recreates the scene, the walls are
kept).
