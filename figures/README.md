# Rebuild the figures

Use the pinned Python dependencies. These commands start at the root of the repository. The output directory is optional. Choosing **generated** keeps the PDF and PNG files separate from all source data.

~~~sh
python -B reproduce.py --figures-only
~~~

Equivalently, to regenerate individual sets after running the data checks, use

~~~sh
python -B figures/spin_slices.py generated
python -B figures/turning.py generated
python -B figures/charge_map.py generated
python -B figures/diagnostics.py generated
python -B figures/point_pattern.py generated
python -B figures/octupole_purity.py generated
python -B figures/figures.py generated
python -B figures/response_plots.py generated
python -B figures/zeros.py generated
~~~

All drawings are made in Matplotlib. The PDFs embed TrueType fonts, the PNGs are at 320 or 600 dpi, and no network or external TeX installation is used.

| Output | What is drawn | Independent input |
|---|---|---|
| spin_slices | Input geometry and a tracked maximum of the weak-octupole response | [Marked turns and phases](check_orientation.py), [neutral channel](../flow/orientation/full.py) |
| finite | Finite-amplitude winding regions | A separate argument-principle count on 224 input circles |
| charge_map | Mixed mass and electric moments, critical spin and direction | [All 36 charge checks](../flow/physical/kn_4d_points.csv) after the boost and the separate gravitational and Maxwell response factors |
| threshold | Three sections of the charge map | Direct symbols from the same 36 four-dimensional checks |
| spin_range | Sign reversals and a fixed-sign control throughout the spin interval | [Equal-output control](../flow/comparison.py) |
| orders | Paths of increasing applied amplitudes and the three choices of readout | [Order tests](../work/ordering/README.md) |
| point_pattern | Two parts of a point-source octupole and the aligned growth | [All four terms](../flow/secular/CALCULATION.md) |
| octupole_purity | How much extra azimuth-three tide preserves a net reversal and when a marked peak turns locally | [Polynomial count, derivative and four-row reconstruction](../flow/secular/SHAPE.md) |
| two_zeros | Spin dependence of the in-phase resonant Love contribution and of the Cartesian growth log | Open blue circles use the [four-dimensional decay coefficients](../four_dimensions/data), normalized with the nonrotating data |
| three_zeros | Applied ratio and normalized spin on the three branches | [Two cubic polynomials and exact count](../flow/octupole/README.md) |
| charges | Separate thresholds of the two mass-driven responses | Symbols from the charged-field solution at $Q/M=3/5$ in [decays.json](../flow/data/decays.json) |
| reversals | Charge reversals at fixed spin for electric quadrupoles and a degree-four tide | [Four charged solutions](../cubic/data/charged.json) and their [rational evaluations](direct_cubic.csv) |
| crossover | Successive Taylor coefficient ratio for a resonant solution | [Horizon recurrence](../horizon/extreme/README.md) |
| phase, locking | Relative quadrupole phases and the shared stationary cancellation | [Quadratic response formula](../horizon/README.md) |

The scripts also write separate panels **gravity**, **electric** and **work**. In the last one, the symmetric response is compared with the directed measurement. [Loading at other rates](../work/loading/README.md) describes how the calibration changes with the path. No plotted symbols are observations or independent noise realizations.

Run **python -B figures/check_points.py** to verify all eight fractions in the CSV against the four all-spin field solutions. In the main spin plots, the assertions compare the decay coefficients and the propagated growth projections before rendering. In the three-branch plot each sampled pair of inputs is independently substituted in both output equations.

The extra **turning** file combines samples of the two orientations with the finite-amplitude map. The normalized profiles in **spin_slices** represent angular harmonic coefficients at different source orientations. They do not trace a horizon or time evolution. At threshold the displayed radius is proportional to the magnitude of the response. Away from threshold it is the orientation that is compared.

The black and red input directions of **charge_map** are projective. The slope is the electric to mass octupole ratio, including its sign. The diagram uses the physical moment matrix up to a positive common factor. Dropping the relative electromagnetic response factor of $-2/5$ would preserve the input direction at the zero but give the wrong ellipse. The two corners where the charge and applied ratio both approach the same unit sign have path-dependent limits. The field check uses open-square values.
