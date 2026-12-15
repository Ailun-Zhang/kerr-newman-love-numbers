# Turning a cubic mass octupole

At fixed dimensionless spin $\chi=a/M$, apply an equatorial quadrupole $\mathcal E r^2P_2(X/r)$ and an independently oriented octupole $Z_g(X+iY)(Z^2-r^2/5)$ plus its conjugate. Supply the electric quadrupole in the ratio $\rho_2=V_2/U_2$ and allow an independent electric octupole $Z_e$. Here $Z$ without a subscript is the spatial coordinate along the spin. All amplitudes refer to the prescribed, centered, stationary comparison. Each angle is a separate experiment.

## Try a case

From the repository root, after installing [the dependencies](../../requirements.txt), run

~~~sh
python -B flow/orientation/orientation.py --charge 1/5 --ratio2 1/2 --spin .5 --mass 1 0 --electric .4 0
python -B flow/orientation/full.py --spin .9 --radius 1/4
python -B flow/orientation/hermite.py
~~~

* [orientation.py](orientation.py) computes the part quadratic in the quadrupole and linear in the octupole, with $M=1$ and $g_{22}=1$. The sample threshold is $s_*=0.5810333445701105$, $\chi_*=0.5692940870957959$. The real input direction is given as a unit vector. Its slope $Z_e/Z_g=0.400862296409613$ can be checked against the [direct field-equation table](../physical/kn_4d_points.csv). A vector avoids division by zero for a purely electric solution. The optional response below the thresholds uses the specified spin and amplitudes. The two **shared** results solve a different question. Impose the same electric-to-mass ratio on the two incident degrees and adjust that ratio and spin together. The first uses $g_{20}/g_{22}=-2$, the second $g_{20}=0$. An endpoint with ratio of magnitude one is included.
* [full.py](full.py) adds the octupole acting on itself. It uses $\mathcal E=1$ by default, hence $g_{22}=3/8$, and $M=1$. Its vacuum scan gives the two possible radii and the winding away from a zero. At arbitrary charge the command also constructs a small finite pair member just above the rank loss and displays both residuals. The function **response** accepts arbitrary complex amplitudes. It includes all three third-order terms in the selected $m=3$ moment. A real source with additional angular harmonics is a different drive.
* [hermite.py](hermite.py) determines the actual count for five regular examples by the signature of the exact rational trace form. It does not sample phases or seek individual roots iteratively. It uses two independent columns for the input and its formal conjugate. The two quotient factors each have nine basis monomials. All four multiplication matrices commute and satisfy the defining equations. The conjugation-even basis and $i$ times the conjugation-odd basis give two real symmetric blocks. The difference between the numbers of positive and negative eigenvalues gives the number of real solutions. The signs follow from the characteristic polynomial of a real symmetric matrix, with zero eigenvalues excluded by full rank. Removing the origin and identifying opposite inputs gives $4,5,5,7,9$ pairs.

These routines return the growth in the separated basis, the independent decay log after subtracting the entire running incident wave, and the in-phase radial connection. For example, one can test that the log vanishes even though the cubic self-interaction remains nonzero at the mixed threshold.

~~~python
# Run with the repository root as working directory.
import sys
sys.path.insert(0, "flow/orientation")
from mpmath import mp
import orientation
import full

mp.dps = 60
s, chi, g, e = orientation.node("1/5", "1/2")
print(orientation.response("1/5", chi, "1/2", g, e)["beta"])
print(full.response("1/5", chi, "1/2", g, e)["beta"])
~~~

The first expression vanishes to roundoff. The second also contains the pure octupole contribution. In a weak-field realization scale **both** applied tides to zero at fixed ratio before taking a long-time limit.

## Independent field calculations

The azimuthal factor is $\exp(im\phi)$ and the time convention is $\exp(-i\omega t)$. For two $22$ inputs the three unordered seed pairs are $PP,PQ,QQ$, from one mass and one electric mode. The choices are $A,B,W$ at $20$ (including the magnetic dipole). The three octupole choices $G,V,D$ include the electric dipole required for the centered frame. For the product with two $22$ legs the last azimuth is $-1$. For the product with one $20$ leg it is $+1$.

1. [seed.py](seed.py) gives the nine plus eighteen labeled seed channels in [kn_rows.json](kn_rows.json) and verifies each independent decay. Keys in each polynomial are the powers of $u=ia/b$ with $b=\sqrt{M^2-Q^2}$. For a repeated $22$ input divide its labeled answer by two when forming a monomial. Count parity relative to the output degree. The axial Maxwell dipole replaces a polar quadrupole and so contributes to a polar output.
2. [charged.py](charged.py) solves the pair and cubic equations on the charged background for five charge and input combinations as polynomials in spin. The incident columns use the linear charging map. In the transverse block the force changes the gravitational dipole, while the translation moves both background monopoles. The calculation then removes every induced future wave before reading the first independent decay.
3. [mixed33.py](../physical/mixed33.py) uses the four-dimensional charged Einstein–Maxwell equations for the physical input harmonics. The two algorithms agree in all 28 mass and electric entries. [The independent controls](../physical/MIXED.md) vary lower free data, rotation, and the electric and magnetic dipoles separately. [The full Kerr metric test](../physical/LOW.md) descends to the actual decay without inferring it from the growth.

## Algebra and limiting cases

[verify.py](verify.py) reconstructs both real matrices, proves signs of the determinant coefficients in a Bernstein basis, checks the ratio-constrained resultants and compares with the independent thresholds. [certify.wl](certify.wl) checks these signs in Wolfram Language. [branches.wl](branches.wl) verifies the positive local cubic coefficient and generic regularity. Its finite-field tests combine a nonvanishing binary resultant with a unit ideal for the four complexified equations and their Jacobian determinant. The leading equations exclude points at infinity. [exceptional.py](exceptional.py) certifies the transverse conditions at the three pure-octupole solutions, including the two lines sharing one spin on Kerr. The proof of existence at exceptional spins is in the paper's Supplemental Material.

~~~sh
python -B flow/orientation/verify.py
python -B flow/orientation/full.py --check
python -B flow/orientation/exceptional.py
python -B flow/orientation/verify.py --full
~~~

~~~wl
Get["flow/orientation/certify.wl"]
Get["flow/orientation/branches.wl"]
Get["flow/physical/metric_rank.wl"]
~~~

The last Wolfram test uses only the saved direct four-dimensional coefficients. The minima are $25829440,48229500,12920096,413281352,2378425500$. They determine the sign of the mixed map throughout the allowed parameter square. The simple rank loss concerns the infinitesimal octupole. The opposite nonzero pair of the full cubic map appears on the higher-spin side.
