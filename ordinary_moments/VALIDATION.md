# Validation and provenance

## What the checks cover

1. **Finite-vector interface.** [check_examples.py](check_examples.py) compares all entries with [exact reference vectors](examples/expected.json). It also checks the zero vector, spin-domain exclusions, charge reversal, changing the unit of length and increasing the output truncation. [charged.wl](examples/charged.wl) independently constructs the inverse decay matrix and solves the triangular systems with exact Wolfram Language arithmetic. It returns the charged table in the order \((E_g,E_e,W_g,W_e)\), the reduced pairing \(175893062299/42436548000\), and the physical value \(19.53287197770013158949906548\ldots\). This optional calculation uses \(M=5/4,Q=3/4,a=1/2,m=3\).
2. **Mixed degree five.** [separate.py](channel/separate.py) recomputes 14 monomials from the Ernst equations through radial grade 13. Each of the two angular chiralities and two extreme projections checks the independent \(x^{-6}\) decay log against \(-2K\alpha\). The group A inputs have azimuths \((2,2,-1)\), group B has \((0,2,1)\). G and V denote incident mass and electric fields. Identical 22 legs carry the monomial factor \(1/2!\). [verify.py](channel/verify.py) compares the new coefficients against [the table](channel/expected.json) only after the solve and verifies 24 symbolic matrix entries. The independent comparison uses just the degree-five arrays from the four-dimensional calculation, [A](channel/independent_A_fixed.json) and [B](channel/independent_B_fixed.json). Their entries are lists of triples \((j,k,c)\) for \(c u^j q^k\) in mass units. These two independent arrays are supplied inputs. Their original four-dimensional derivation is outside this command.
3. **Cubic octupole in four dimensions.** [mixed.py](electric/mixed.py) solves the Einstein–Maxwell equations through spin order four with seed mass \(b=1\), \(u=ia\), using a regular radial basis through inverse-radius grade 40. It reads the angularly calibrated ordinary and logarithmic coefficients through grade 19. [Z.json](electric/engine/Z.json) supplies the regular linear mass octupole. The Maxwell leg and the nonlinear fields are computed in the run. No cubic solution or predicted cubic moment is supplied to the field solver. The JSON measurements are in the seed basis after restoring the **physical** center.
4. **Two distinct comparisons.** [validate.py](electric/validate.py) tests the two 33 moments in eight compensated settings. Omitting \(4qA/5\) from the coefficient of \(u^2 E_{11}\) in the ninth setting produces the expected nonzero difference at \(u^2\) in both species. The changed problem agrees with its own prediction. [allwaves.py](electric/allwaves.py) uses each solution’s actual growth to predict the ordinary coefficients at degrees 3 through 9, including the changed problem. All nine settings must pass. There are \(9\times 2\times 7=126\) checks. Each checks a polynomial through \(u^4\). The even and odd spatial channels alternate with degree for this product.

| Physical \(q\) | Seed octupoles \((A,B)\) with compensation |
|---|---|
| \(0\) | \((1,2/3)\) |
| \(3/5\) | \((1,-2/3), (5/4,-3/4), (-3/4,5/4), (0,1), (1,0)\) |
| \(-5/13\) | \((1,2/3), (1,0)\) |

The additional uncorrected case is \((q,A,B)=(3/5,1,-2/3)\). The signed parameters refer to the positive and negative charges of the black hole.

## Checking the arithmetic used by the interface

[check_fields.py](check_fields.py) transforms the measured seed growth and decay into physical components. It uses [raw.py](raw.py) directly on the measured input. Both factors of \(1/b\) in the two charge transformations combine into \(1/b^2\). With \(P=\pi ma\coth(\pi ma/d)\) factored out, the entire ordinary operator is rational for rational \(M,Q,a\). Its signed pairing is checked exactly for every vector.

In the octupole test the supplied growing series ends at spin power four and degree seven. A path from growth degree \(k\) through separated degree \(n\) to output degree \(l\le9\) has degree at most \(4+(k-n)+2n+(l-n)\le20\) in \(a\) after removing \(P\). Twenty-one rational evaluations therefore determine the polynomial. The script retains the terms through \(a^4\), restores
\[
 P=1+(18\zeta(2)-1/2)a^2+(-1/8+9\zeta(2)-162\zeta(4))a^4+O(a^6),
\]
and compares each rational coefficient of \(1,\zeta(2),\zeta(4)\) separately. This verifies the finite-vector implementation against the field equations at the stated spin order. The interpolation points are a device for exact coefficient extraction. They do not extend the accuracy of a truncated spin expansion to fast rotation.

## Isolated run record

The complete calculation was run from a fresh copy, with no precomputed nonlinear solution or external research directories on the import path. Python 3.12.13, python-flint 0.9.0, SymPy 1.14.0 and mpmath 1.4.1 were used. The single-worker field and channel run took approximately 529 seconds on the test machine. Runtime will depend on hardware.

The 14 coefficients, 56 projections and 24 symbolic comparison entries passed. All eight compensated 33 pairs agreed. Both spin-squared discrepancies were detected in the ninth setting. All 126 ordinary coefficients agreed through fourth order in spin. An independent call to the finite-vector implementation using the regenerated field measurements reproduced the same 126 entries. The standalone examples, charge reversal, length scaling and invalid-input tests passed. The optional Wolfram calculation reproduced the exact charged vector and pairing.

[reference_run.json](reference_run.json) records the counts, the nonzero wrong-dipole residuals and checksums of the 12 detailed records. In the residual polynomials `t` denotes \(\zeta(2)\). These checksums use SHA-256 on the parsed JSON serialized in Python with `json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("ascii")`. The calculation never imports this reference record.

## Sources and licensing

Alan Zhang’s earlier Kerr–Newman tides code, DOI 10.5281/zenodo.25248655, supplies the [stationary recurrence](channel/series) and the metric, angular and Hertz routines used by the [four-dimensional solver](electric/engine). The latter directory also contains the ingoing radial and geometric measurement routines adapted to this calculation. The [original MIT license](LICENSE) and copyright notice are retained. The two degree-five input arrays and the linear mass wave are the only external field data in the reproduction calculations. No network access is required during a run.
