"""Exact checks of the Maxwell projections, angular identity and radial weights."""
import sympy as sp


def verify():
    x, y, u, m, a, b = sp.symbols("x y u m a b")
    S = 1-y**2
    r = x+1
    Delta = x**2-1-u**2
    A = Delta+u**2*S
    Sigma = r*r-u*u*y*y
    h, k, dh, dk = sp.symbols("H K H1 K1")
    p, q, dp, dq = sp.symbols("P Q P1 Q1")
    Jt = S*dh-m*h
    Jf = S*dk-m*k
    d2p = (a*p+2*u*m*dp)/Delta
    d2q = (b*q-2*u*m*dq)/Delta
    T = h*p-u*Jt*dp/a
    V = k*q+u*Jf*dq/b
    Tr = h*dp-u*Jt*d2p/a
    Vr = k*dq+u*Jf*d2q/b

    def dy(z):
        return (z.diff(y)+dh*z.diff(h)+dk*z.diff(k)
                +(2*y*dh-(a-m**2/S)*h)*z.diff(dh)/S
                +(2*y*dk-(b-m**2/S)*k)*z.diff(dk)/S)

    # The signed projections of zeta-bar. The common factor exp(i m phi + um I)
    # has been stripped, and N_sigma annihilates x-u y.
    for sign, radial in ((1, (S*dk+m*k)*q/Delta), (-1, Jf*d2q/b)):
        direction = u*Vr+dy(V)+(u**2*m/Delta+sign*m*A/(Delta*S))*V
        assert sp.factor(sp.together(S*direction/A-radial)) == 0

    omega = 1/(r+u*y)-1/(r-u*y)-4*u*y*r/(Sigma*A)
    assert sp.cancel(omega+2*u*y/A) == 0
    density = Delta*(T*Vr-Tr*V+(2*u*m/Delta+omega)*T*V)/A
    divergence = dy((h*k*p*q-Delta*T*V/A)/u)
    angular = Jt*Jf*(a*p*dq-b*dp*q+2*u*m*dp*dq)/(S*a*b)
    assert sp.factor(sp.together(density-divergence-angular)) == 0
    print("Maxwell projectors, twist sign and local angular divergence passed.")

    # Signed azimuth +m on the field and -m on the test. Orthogonal spins share
    # one radial scale after the appropriate change of variables.
    for j in (1, 2):
        P = Delta**j*p
        dP = Delta**j*(dp+(2*x*j+u*m)*p/Delta)
        F = q
        dF = dq-u*m*q/Delta
        W = Delta*(P*dF-dP*F)+(2*x*j+2*u*m)*P*F
        assert sp.cancel(W-Delta**(j+1)*(p*dq-dp*q)) == 0
    print("Both signed radial Wronskians passed.")
