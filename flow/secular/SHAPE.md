# How pure must the applied octupole be?

This is a check on the reversal of the calibrated, spin-odd independent decay logarithm in Sec. S12. The frame, fixed-amplitude history and spin subtraction are given in [the field calculation](CALCULATION.md). The selected derivative is quadratic in the quadrupole and linear in the octupole. The extra harmonic forces a zero-azimuth pair. A finite Love coefficient for the resulting secular solution requires a separate prescription.

## What the amplitude means

Keep the equatorial quadrupole fixed. For $y=\chi^2$ with $0<y<1$, use $v=\exp(-i\psi)$, $c_{31}=-15v/16$ and $c_{33}=5\eta v^3/16$. Add the complex conjugates. The shape parameter $\eta$ can be complex and is fixed over the scan. Its magnitude gives the fraction of the point-source $m=3$ amplitude when the $|m|=1$ amplitude is held fixed. In the monic harmonics $|c_{33}/c_{31}|=|\eta|/3$. The minus sign in $c_{31}$ shifts the starting orientation of the $|m|=1$ scan by a half turn.

Take the spin-odd part at fixed signed azimuths, before restoring the phases. The four rows in Eq. (S170) have a common conversion from in-phase growth to odd decay. Their sum, apart from this factor and the common dimensional prefactor, is $F/264$ with

$$
 F(v)=Av^3-Bv+C/v,\qquad
 A=56(1-25y)\eta,\quad B=42+264y,\quad C=443y-14 .
$$

A marked maximum follows $-\arg F/3$ up to a fixed offset. The winding $W$ is measured relative to $v$. In a scan through $360^\circ$ of increasing $\psi$ the displacement is $120^\circ W$. The marked maximum is undefined at zeros.

## A test for an arbitrary complex shape

Let $P(t)=At^2-Bt+C$, where $t=v^2$. Then $F=P(t)/v$ and $W=2N-1$, with $N$ the number of roots of $P$ in the open unit disk, counting multiplicities. A circle through a zero has no winding. Put $P^\#(t)=\bar A-Bt+Ct^2$, $D=C^2-|A|^2$ and $H=B|C-A|$.

On the circle $|P|=|P^\#|$. When $D>0$ and the circle has no zero, Rouché's theorem gives $P$ the same count as $C P-A P^\#=D-B(C-A)t$. For $D<0$ this difference has the count of $P^\#$ instead. At a zero of the difference on the circle and $D\ne0$, both polynomials must vanish. This proves the following complete test.

| Condition | Result |
|---|---|
| $D>H$ | $W=-1$ |
| $D<-H$ | $W=+3$ |
| $\vert D\vert <H$ | $W=+1$ |
| $\vert D\vert =H>0$ | Zero on the circle |
| $D=H=0$ | $A=C$. Then $P(t)/t=2C\cos(\arg t)-B$ on the circle. There is a zero for $2\vert C\vert \ge B$, otherwise $W=+1$. |

For $D=0$ and $H>0$, the difference is nonzero on the circle, so continuity supplies the count. The test also covers a linear polynomial and $C=0$.

## Real mixtures and two distinct tolerances

For $0\le\eta\le1$ real, $P(1)>0$ gives $C>B+|A|$, so $W=-1$. For $P(-1)<0$, $|A|>B+C$ with $C>0$ and $A<0$, so $W=+3$. When $P(1)<0<P(-1)$ there is exactly one root in the disk. Thus

- The negative winding is possible in this interval only for $\eta<41/448$, above $y=56(1-\eta)/(179-1400\eta)$.
- Winding $+3$ is possible only for $\eta>35/64$, above $y=(28+56\eta)/(1400\eta-707)$.
- The other regular mixtures have $W=+1$. Equality on either spin curve gives a zero.

For $\eta=1$ the spin boundary is $y=4/33$. The cancellation occurs at $\psi=90^\circ$ and $270^\circ$. The aligned sum at $\psi=0$ is always $-37y/8$ in the physical growth normalization. Only an independent rotation of this octupole shape relative to the quadrupole could test its winding. A single companion fixes their relative orientation.

For $y>56/179$ and arbitrary relative phase, the largest open disk about $\eta=0$ on which $W=-1$ has radius $(179y-56)/(1400y-56)$. Indeed $C>B+|A|$ inside the disk and positive real $\eta$ on its boundary gives $P(1)=0$. The largest disk guaranteeing a strictly negative peak derivative at **every** orientation has one third of this radius, from Eq. (S174). At $\chi=0.9$ the two limits are $809/9800$ and $809/29400$. For the latter boundary the derivative is zero at $v^2=-1$ for negative real $\eta$.

## Verification

Run **python -B flow/secular/shape.py** or **Get["flow/secular/shape.wl"]** from the repository root. The Python code checks rational inputs, including singular and near-singular examples, and compares the count with sampled phases from the four field rows. It skips numerical circles with a sample too close to zero or an unresolved phase step. The exact rule uses no angular mesh. The Wolfram code checks 13 identities and six exact parameter conditions. The expected result is **{"PASS",13,6}**. For direct use import **winding(y, er, ei=0)** and **tolerance(y)** from [shape.py](shape.py), passing rational real and imaginary parts of $\eta$ and rational $y$.
