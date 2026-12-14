# TODO

## Fire: what looks wrong

1. **The flame is brown inside.** A real flame has a bright yellow-orange body. Ours is a
   thin bright sheet around a brown, murky core. Likely causes, not yet verified:
   - Burning happens only in a sheet one or two gas cells thick, where vapour meets air.
     The fuel-rich core inside it never gets hot.
   - That core is full of soot at roughly 900–1300 K. Soot that cool glows dimly but
     still blocks the light from behind, so it reads as brown. In real pool fires the
     soot in the luminous zone is hot, around 1100–1400 K, and glows orange-yellow.
   - Most of the vapour is lost before it burns (item 4), which starves the flame.
   - The camera exposure is pinned to a 1400 K flame, and there is no tone curve for
     soot that is cooler than that.

   Start by reading T, soot and fuel per pixel in a brown patch. That shows whether this
   is physics (heat release and mixing) or the render (soot emissivity, exposure).

2. **The oil–flame boundary is pixelated.** It shows stair steps and stray pixels where
   the flame meets the oil. Likely causes:
   - The gas cells are 2.5 cm, about 4 px on screen, and the obstacle mask made from the
     liquid particles is all-or-nothing per cell.
   - Cells inside the liquid hold a copy of the gas beside them, and the render
     interpolates through them.
   - The heat-shimmer refraction takes a gradient across the obstacle edge.

   Fix ideas:
   - Sample the gas in the render with the obstacles in mind, skipping solid cells.
   - Clip the gas against the liquid's own smooth field instead of the cell mask.
   - Turn the refraction off next to obstacles.

3. **There are bright speckled dots inside the flame column,** a regular grid of them
   that shows in close-ups. The cause is unknown. Check whether the refraction is
   sampling the background grid lines, and whether bloom is involved.

## Fire: physics

4. **The gas does not conserve mass.** This is the biggest problem.
   - About 70 % of the vapour is lost within 25 cm of a burning surface, so the heat
     released is only 25–30 % of what the vapour carries.
   - Rising oil smoke that is not burning gains about 2× its mass instead.
   - The root cause is the collocated grid: central-difference divergence and gradient
     paired with a compact Laplacian leave a checkerboard null space. On top of that,
     density is implied from temperature and composition, not carried.
   - The fix is a staggered (MAC) grid with flux-form (finite-volume) advection of the
     conserved quantities.
5. **Gas drifts downward into a checkerboard sink near the floor.** Same root cause as
   item 4.
6. **The surface and the gas disagree on the fuel's weight.** `fire.js` computes the
   surface vapour mass fraction with whole oil molecules (`th.M` = 0.885 kg/mol). The gas
   carries the fuel as a 0.1 kg/mol surrogate. Settle on one model.
7. **Several constants are fitted:** soot yield, fuel cracking (`K_PYR`, `E_PYR`), the
   sub-grid mixing (`MIX0`, `MIX1`, `DIFF_T`) and `DRAG`. Check them against data: flame
   height, a radiative fraction of 30–40 %, and smoke yield.
8. **The fire is a 2D line fire.** For the same heat per metre such fires are taller than
   round ones, and a burning 1.2 m vat would stand taller than the tank. Choose scene
   sizes with that in mind, or model the finite depth.
9. **Water on burning oil does nothing dramatic.** The water sinks, heats to 100 °C and
   steams, with no boil-over or burst. The classic grease-fire effect needs water that
   boils under the oil to push the oil up and out.
10. **Flame spread over cold oil happens in the gas only.** Over real liquids below their
    flash point it is driven by surface-tension flow in the liquid itself (Marangoni).
11. **The Fryer has no heat source.** The vat walls pass no heat and there is no stove,
    so hot oil can only cool down.

## Performance and UX

12. **The gas feedback readback costs about 2.3 ms of main-thread time per read**
    (`getBufferSubData`, about 345 KB). Read fewer rows, or read every other frame.
13. **The torch is hard to use.**
    - Its cone is barely visible.
    - Cold oil needs about 10 s of torch, and nothing on screen says the oil is heating
      up. A surface temperature readout or a heating glow would help.
14. **The flame in Simple graphics is plain:** a thin orange outline around a dark core.
