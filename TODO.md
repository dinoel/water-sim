# Fire checklist

The [fire model and calibration notes](README.md#fire) describe the checks,
their reference data and the limits of the 2D approximation.

## Appearance

- [x] 1. Brighten the body of the flame. In the original Fryer run the core
  5–20 cm above the oil held 27–71% fuel and 0.34–0.85% soot at 878–1100 K.
  The dark region persisted without bloom or refraction. Transport now carries
  heat and fuel together and the exposure curve lifts warm soot.
- [x] 2. Clip against the liquid field in Pretty, filter only gas samples and
  disable refraction across obstacle edges.
- [x] 3. Smooth cell peaks with a quadratic B-spline, limit reaction highlights
  before bloom and suppress refracted grid lines through opaque soot. The WebGL
  test checks every pixel in a uniform luminous patch.

## Physics

- [x] 4. Carry gas density, species and sensible heat with shared face fluxes.
  Check mass in a sealed chamber and account for exhaust in a burning plume.
- [x] 5. Use staggered velocities for pressure projection. Test a heavy layer
  against the floor for drift and fuel loss.
- [x] 6. Share the 100 g/mol vapour surrogate and the pressure curve across
  evaporation, the gas and rendering.
- [x] 7. Check fitted coefficients against height, radiation and smoke yield.
  Run [the line-fire benchmark](test/gas.html?calibrate) to repeat the comparison.
- [x] 8. Size the Fryer for a line flame with a 45 cm opening.
- [x] 9. Use steam expansion under oil to lift and eject it.
- [x] 10. Include Marangoni flow and heat exchange along the surface.
- [x] 11. Heat the Fryer from a thermostatic plate.

## Performance and controls

- [x] 12. Read gas feedback on alternate frames while retaining GPU radiation
  updates every simulated frame.
- [x] 13. Show the torch cone and nearby skin temperature in °C.
- [x] 14. Give Simple the same luminous soot model and a screen colour curve.
