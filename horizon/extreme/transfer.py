"""Independent checks of the Love coefficient from the two horizons.

Compare the physical ingoing branch, a real-interval integral of a forced
source, the monodromy of the current outside both horizons, and the even
part of a generic-degree connection. Includes a rational particular field
and an extra free incident solution. All dimensions use the same length unit.
"""

from mpmath import mp

mp.dps = 106


def check(ell, j, d, sigma):
    d, sigma = mp.mpf(d), mp.mpf(sigma)   # sigma = m a/d, with its sign
    theta = mp.pi * sigma
    z = mp.j * sigma
    p = z * d
    n = ell - j
    # U is monic in x. Evaluate the regular polynomial directly at both horizons.
    coefficients = [mp.mpc(1)]
    for k in range(n - 1, -1, -1):
        factor = 2 * (k + 1) * (p + (k + j + 1) * d) / ((n - k) * (k + ell + j + 1))
        coefficients.append(coefficients[-1] * factor)

    def u(x):
        return mp.polyval(coefficients, x - d)

    def source(x):
        # Add L V with a pole away from both real horizons. The Wronskian
        # of the ordinary particular V must not affect either readout.
        b = 2 * d + mp.j * d / 4
        v = (x + b)**(-2) + x**(n + 2)
        v1 = -2 * (x + b)**(-3) + (n + 2) * x**(n + 1)
        v2 = 6 * (x + b)**(-4) + (n + 2) * (n + 1) * x**n
        return ((x*x - d*d)*v2 + 2*((j + 1)*x + p)*v1 -
                n*(ell + j + 1)*v + (2*ell + 1)*u(x))

    def weight(x, real):
        argument = (x - d) / (x + d)
        if real:
            argument = abs(argument)
        return (x*x - d*d)**j * mp.exp(z * mp.log(argument))

    def wronskian_prime(x, real):
        return -weight(x, real)*u(x)*source(x)/(2*ell + 1)

    # Integrate from the future event horizon to the inner root on the real axis.
    interior = mp.quad(lambda x: wronskian_prime(x, True), [d, 0, -d])
    # Positive contour enclosing both roots and the additional rational pole.
    # All evaluations stay in the exterior Laurent domain, |x| = 6 d.
    samples = 384
    circle = [6 * d * mp.expjpi(mp.mpf(2*k) / samples) for k in range(samples)]
    beta = mp.fsum(x * wronskian_prime(x, False) for x in circle) / samples

    # Independently differentiate the exact future-regular Gauss solution and
    # its x derivative at a real point close to the inner horizon.
    with mp.workdps(216):
        t = mp.mpf("1e-79")
        x = d * (2*t - 1)

        def gauss(nu, dx):
            a, b, c = j - nu, nu + j + 1, j + 1 + z
            norm = ((2*d)**(nu-j) * mp.gamma(b)*mp.gamma(nu+1+z)
                    / (mp.gamma(2*nu+1)*mp.gamma(c)))
            if dx:
                return -norm*a*b*mp.hyp2f1(a+1,b+1,c+1,1-t)/(2*d*c)
            return norm*mp.hyp2f1(a,b,c,1-t)

        f, fx = (mp.diff(lambda v: gauss(v, dx), ell, addprec=240) for dx in [0, 1])
        v, vx = mp.polyval(coefficients, x-d, derivative=True)
        pole = x + 2*d + mp.j*d/4
        f += pole**(-2) + x**(n+2) + 17*v
        fx += -2*pole**(-3) + (n+2)*x**(n+1) + 17*vx
        at_root = -(x*x-d*d)*weight(x, True)*(v*fx-vx*f)/(2*ell+1)

    # The finite radial derivative is evaluated independently at generic degree.
    def coefficient(nu):
        return (mp.power(2*d, 2*nu+1)*mp.gammaprod(
            [-2*nu-1,nu+1+j,nu+1+z],[2*nu+1,j-nu,z-nu]))

    h = mp.mpf("1e-35")
    even = mp.re(coefficient(ell+h) - coefficient(ell-h))/(2*h)
    upper = mp.exp(-theta)*at_root
    lower = mp.exp(theta)*at_root
    return [abs(at_root / interior - 1),
            abs((upper-lower)/(2*mp.pi*mp.j*beta) - 1),
            abs((upper+lower)/(4*even) - 1)]


if __name__ == "__main__":
    tests = [(1,1,".37","-.3"), (2,2,".81","1.5"), (3,1,".6","-1.8"),
             (4,2,"1.1","-.001"), (6,2,".47","3.2"), (6,1,".91","-2.4"),
             (7,2,".25","9.5")]
    errs = []
    for row in tests:
        values = check(*row)
        print(row, "maximum relative error", mp.nstr(max(values), 5), flush=True)
        errs.extend(values)
    if not all(e < mp.mpf("1e-51") for e in errs):
        raise ValueError("Insufficient agreement between the four extractions.")
    print(len(errs), "comparisons passed. Maximum relative error", mp.nstr(max(errs), 6))
