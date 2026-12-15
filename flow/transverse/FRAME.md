# What changes when the transverse axes are transported radially?

The [stationary proof](README.md) requires one common power representative on all lower blocks. This example compares it to another precise choice of angular identification in the matching region. It does not define an observer-independent angular velocity.

## A pair of Maxwell octupoles

Use the neutral seed with $b=1$, $u=ia$ and the monic harmonics $Y_{\ell m}$. Each distinct amplitude label is used once. Apply the electric Maxwell solids $V_{33},V_{3,-2}$. The metric on each incident leg is unperturbed. The pair has $m=1$.

Fix all previously solved fields, the higher nonisometric gauge components and the finite center and spin orientation at a reference radius. Let $P_0$ be the coefficient of $xX_A$ in the pair orbit metric $h_{xA}$ and $J$ the coefficient of $x^{-2}Y_{11}\log x$ in $(\delta\xi-\delta\bar\xi)/2$, where $X_A=(Y_{11}/S,S\partial_yY_{11})$. With the active displacement convention, $c_R R_1\log x$ gives
$$
 \Delta P_0=c_R,\qquad \Delta J=-u c_R,\qquad
 \Theta=P_0+J/u .
$$
Thus $\Theta$ is invariant under this radial redistribution in the fixed slice. An ordinary finite tilt changes the reference orientation but cannot alter this coefficient. A power representative has $J=0,\ P_0=\Theta$. Choosing zero transverse angular shift at this grade, so that the angles follow the normals to the radial spheres in this component, gives $P_0=0,\ J=u\Theta$. The corresponding translation comparison uses $P_e-K_g/2$ at $k=-1$ and the log of the mass dipole.

The [direct check](check.py) solves the orbit equations through eight grades and extracts the curl of the **completed** mixed metric, using $\partial_y X_w-\partial_w X_y=-2Y_{11}$. It gives
$$
 \boxed{\ \Theta=-\frac{256}{525}-\frac{1696}{525}a^2
                   -\frac{16948}{5775}a^4-\frac{1864}{405405}a^6.\ }
$$
This is nonzero throughout the real subextremal interval. The ordinary $xY_{11}$ coefficients in $(\xi,\bar\xi)$ are $(c,-c)$, where
$$
 c=-\frac{128}{525}-\frac{64}{35}a^2-\frac{352}{175}a^4 .
$$
This latter coefficient is given in the complex Fourier convention of the [balance calculation](../series/balance.py). Interpreting it in a real vector basis also requires converting the azimuthal and twist conventions.

## Rotation of a third tide

Add an electric gravitational solid $G_{4,3}$. The two other pairs have weights $6$ and $1$, and the total is $4$. Neither mixed Maxwell and gravitational pair sources a metric on this neutral background. The transformation from the power representative of the Maxwell pair to zero transverse shift is generated at leading order by $-\Theta R_1\log x$. Since
$$
 R_1=e^w\!\left(\sqrt S\,\partial_y+
                      \frac{y}{\sqrt S}\partial_w\right),\qquad
 R_1 Y_{4,3}=Y_{44},
$$
it adds $-\Theta x^4Y_{44}\log x$ to the raw gravitational potential on the full product. The coupling is allowed even though every incident weight has magnitude at least two.

In the matched power frame, both normalized gravitational projections give
$$
 \alpha_{44}=-\frac{11405568}{17892875}
              -\frac{3171431584}{483107625}a^2
              -\frac{8683616}{1288287}a^4 .
$$
For a static comparison, set $u=0$ **before** solving the lower equations. In this electric example no transverse force or torque is required at zero spin. The static solve fixes the extra rotations to zero, solves the seven nonempty blocks and checks every quotient equation through the retained orders. Its result is
$$
 \alpha_{44}^{\rm static}=-\frac{8041984}{53678625},
 \qquad
 \lim_{a\to0}\alpha_{44}-\alpha_{44}^{\rm static}=-\frac{256}{525},
 \qquad
 \lim_{a\to0}(\alpha_{44}-\Theta)=\alpha_{44}^{\rm static}.
$$
This is a nonuniform limit of the selected transverse frame. It does not signal a singularity of the black hole. Subtracting the rotation here compares the leading growing coefficient. A full response in the alternative frame would also need its transformed lower fields, source and reference wave.

The usual final growth deficit is $3+3+4-4=6$. On the Maxwell pair this reaches $k=0$ but misses the $k=-2$ condition determining the angular shift. As a diagnostic the full test deliberately stops at six and verifies, as a polynomial in spin,
$$
 \alpha_{44}^{(8)}-\alpha_{44}^{(6)}=\Theta .
$$
Only the eight-grade construction supplies the required lower data in this calculation. The short result by itself does not implement the alternative physical prescription.

## A log in the completed growing dipole

There is a separate issue when the **output** has weight one. Consider three distinct labels $G_{22},G_{22},G_{3,-3}$. The root $x^1Y_{11}$ in the coefficient of $\log x$ on each of the two chiral gravitational potentials is
$$
  \frac{70656}{275}u^4-\frac{10770944}{155925}u^2 .
$$
For the mixed triple $V_{22},V_{22},G_{3,-3}$ the same extraction gives
$$
 -\frac{848384}{121275}u^4+\frac{109408}{40425}u^2 .
$$
To check what these numbers mean, project the full log onto its radiative modes of degrees two through seven, separately in the two helicities. Rebuild each homogeneous gravitational mode with its [complete Hertz field](../../reflection/README.md), and add them with the measured amplitudes. The future and past reconstructions agree through the growing powers. Reading the induced dipole of this sum gives the two numbers above with exact zero residual in both chiralities. The selected $x^{-2}$ gravitational dipole log is zero in this gauge. Thus a nonzero growing dipole log can be the required completion of the running radiative field. No independent logarithmic uniform force is needed.

All results use the coefficient of the fully labeled product. Rewriting the two equal $22$ inputs as a single squared amplitude divides the last two numbers by two. The tests and the symbolic pivot check are described in [the reproduction instructions](README.md).
