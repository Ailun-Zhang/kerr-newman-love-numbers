# Interactive figures for Cubic Love Numbers of Kerr–Newman Black Holes

Alan Zhang · v0.3.0

Only [the standalone HTML](../docs/index.html) is needed. Open it directly in a browser. The English and Chinese views, numerical kernels, 3D input surface, plots and CSV export all run locally. There are no remote scripts, data files or fonts.

## Explore

- **Figs. 1–2.** Compare the marked peak at 0° and 360° at each preset spin. Use the ψ slider, the arrow keys with that slider focused, the ±15° buttons or the gold handle. **Show terms** adds the three phase contributions head to tail. At the critical spin in the weak limit, two orientations give zero response. **Finite ratio** restores the pure octupole term. Select a radius in the winding diagram or use an exact zero preset.
- **Fig. 3.** Start at q = 0.20, ρ₂ = 0.50. Compare **Mass only** and **Cancel both**. The null at s∗ = 0.58103334457 has physical amplitude ratio \(Z_e/Z_g=0.40086229641\). Vary charge or the quadrupole ratio to move this point. A dark lock button means the corresponding control follows the threshold.
- **中文说明**　点击右上角的“中文”。在图 1–2 中选中 ψ 滑杆后，可以用键盘方向键逐度改变方位角，观察标记峰在整圈扫描中的净位移。图 3 先选“仅质量场”，再选“同时归零”，比较两种八极场组合产生的质量和电响应。

Each orientation is a separate stationary experiment. The figures isolate the cubic resonance in the unit-power radial convention. The charged panel keeps the mixed terms linear in the real octupole amplitudes. The physical map \(\mathsf B\,\mathrm{diag}(1,-2/5)\,\mathsf R\,\mathsf B^{-1}\) retains both propagation channels. Each ellipse has its own unit major semiaxis. These quantities alone do not specify a binary waveform or a complete conservative coupling.

## A quadrupole prediction

[Open the independent pulse comparison](https://ailun-zhang.github.io/kerr-newman-love-numbers/?chi=critical&r=weak&psi=0#pulse). Vary the magnitude of the calibrated quadrupole ratio or use the reversal button. The curve gives the ratio of the two mixed octupole coefficients from Eqs. (39) through (42) of the [pulse paper](https://doi.org/10.5281/zenodo.25456386). The pulse calculation is a prediction in the slow limit at zero charge. A short pulse can give the wrong sign. An orbit probes a different quantity, explained in the [inspiral paper](https://doi.org/10.5281/zenodo.25456419).

## Share a view

On HTTP or HTTPS pages, **Share view** selects a link to the active experiment. Use the system Copy command. Escape closes the link field. No clipboard access, history writes or saved settings are required. **Download offline HTML** targets the standalone figure, which opens at its defaults. To restore a specific view, use a link or append its query string after the file name.

| Experiment | Suffix to append to the page address |
| --- | --- |
| English default | No suffix |
| 简体中文 | `?lang=zh` or `#zh` |
| Weak reversal after one turn | `?chi=0.9&r=weak&psi=360` |
| Weak critical cancellation in Chinese | `?lang=zh&chi=critical&r=weak&psi=0&terms=1` |
| Finite real pair | `?chi=0.9&r=real&psi=180&terms=1` |
| Finite imaginary pair | `?chi=0.9&r=imag&psi=90` |
| Three turns of the coefficient | `?chi=0.9&r=5.57&psi=259&terms=1&relative=1` |
| Charged example with both locks active | `?view=charge&q=0.2&rho2=0.5&s=critical&alpha=null` |
| Charged example in Chinese, mass only | `?lang=zh&view=charge&q=-0.2&rho2=-0.5&s=critical&alpha=0` |
| Independent spin and mixture angle | `?view=charge&q=-0.88&rho2=0.5&s=0.445&alpha=63` |

The Kerr controls span 0 ≤ χ ≤ 0.999, 0.001 ≤ r ≤ 6 and 0° ≤ ψ ≤ 360°. The weak limit uses `r=weak`. The parameters `r=real` and `r=imag` restore exact cancellation radii at the selected spin. A real pair requires χ > √(56/179). The critical-spin preset uses `chi=critical`. The option `terms=1` enables the vector sum, while `relative=1` uses a common profile amplitude scale across the scan. Scans through zeros always use this scale and leave the winding undefined. The CSV contains 361 integer orientations including both endpoints. Its r = 0 rows refer to the limits of \(f/r\) and \(k_{33,\mathrm{res}}/(M^{10}\mathcal E^3r)\). Tracked angle, shift and winding stay blank on a scan through a zero.

For `view=charge`, the parameters are `q` in [−0.99, 0.99], `rho2` in [−1, 1], `s` in [0, 0.999] or `critical`, and the mixture angle `alpha` in [−180°, 180°] or `null`. Independent numeric values release the corresponding lock. Use decimal points and degree values without a degree symbol. Invalid numeric values revert to defaults. The controls round χ to 0.001, charge and quadrupole ratio to 0.01 and ψ to a degree. Symbolic roots bypass slider rounding.

## Verify

Run the optional checks from the directory containing **qa.py** and **qa.cjs**. They accept a sibling **index.html** or **../docs/index.html** and look for an ancestor containing **flow/orientation/**. Pass **--release PATH** if the numerical package is elsewhere.

~~~sh
python -B qa.py --browser chrome --browser msedge
node pulse_test.cjs chrome
node pulse_test.cjs msedge
~~~

The harness requires Python 3.12 with NumPy and mpmath, Node.js, a Playwright JavaScript installation resolvable by Node, and a local browser. Choose only the installed channel if necessary. **--browser chromium** targets Playwright’s local Chromium build. **--screenshots DIR** saves optional evidence files.

The tests compare 75 Kerr scans at 20 angles each and 35 charged null directions at seven spins each. The companion Python kernels run at 70 decimal digits. A separate NumPy phase unwrap and a high-precision singular value decomposition check the peak shifts and normalized physical matrices. Reported errors are absolute differences divided by the larger of one and the absolute reference value.

Each browser runs in an isolated offline context. The sharing checks intercept a reserved HTTPS address and fulfill it in memory, without a server. The tests cover both views and languages, keyboard and pointer controls, a complete scan with pause and resume, CSV export, restored links, malformed parameters and responsive layouts. Mobile checks use browser emulation. The harness checks the native HTML download link and filename, then replays the target as an intercepted attachment to compare the bytes offline. This tests local browser behavior and numerical agreement at the sampled inputs. It does not test a live deployment.

The pulse check tests the inversion at 1000 spins, the sign on either side of the zero, the limiting waveform and the bilingual layout at seven widths. The checks use a fresh offline browser context.
