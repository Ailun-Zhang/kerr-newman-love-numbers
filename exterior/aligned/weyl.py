"""Exact vacuum Ernst and quotient equations of the quadrupole-distorted Kerr family.
Polynomial proof in formal variables x,y,lambda,f,h. f and h have prescribed
logarithmic derivatives. No order-by-order source truncation.
"""
import flint
flint.ctx.threads=1
ctx=flint.fmpq_mpoly_ctx.get(['x','y','lam','f','h'])
x,y,m,f,h=ctx.gens()
D=x*x-1
S=1-y*y
T=x*x-y*y
R=x*x+y*y-1
W2=(3*x*x*y*y-R)/2
U=m*(W2-1)
V=m*m*(W2**2-R*x*x*y*y)-2*m*x*S
gf=2*m*(x-y)*(1+x*y)
gh=2*m*(x+y)*(1-x*y)
def der(v,i):
    return v.derivative(i)+v.derivative(3)*f*gf.derivative(i)+v.derivative(4)*h*gh.derivative(i)
def dx(v):return der(v,0)
def dy(v):return der(v,1)
p=1+f*h
q=1-f*h
t=f-h
w=f+h
A=D*p**2-S*t**2
B=(x*p+q)**2+(y*t+w)**2
C=D*p*(t+y*w)+S*t*(p+x*q)
L=y*t*q-x*p*w
def grad(N):return [(d(N)+2*d(U)*N)*B-N*d(B)for d in (dx,dy)]
def norm2(J,K):return D*J[0]*K[0]+S*J[1]*K[1]
def lap(J):
    return B*(dx(D*J[0])+dy(S*J[1])+2*norm2([dx(U),dy(U)],J))-2*norm2([dx(B),dy(B)],J)
def verify():
    j,k=grad(A),grad(2*L)
    assert not D*k[0]-2*((dy(C)-2*dy(U)*C)*A-C*dy(A))
    assert not S*k[1]+2*((dx(C)-2*dx(U)*C)*A-C*dx(A))
    print('Both twist equations')
    assert not A*lap(j)-norm2(j,j)+norm2(k,k)
    assert not A*lap(k)-2*norm2(j,k)
    print('Real and imaginary Ernst equations')
    Bx=j[0]**2+k[0]**2
    By=j[1]**2+k[1]**2
    Bxy=j[0]*j[1]+k[0]*k[1]
    def gamma(d):
        # 4 (x²-y²) F² k_i B^4 e^(-4U).
        return 2*A*B**2*(T*(d(A)+2*d(V)*A)-d(T)*A)
    assert not gamma(dx)-S*(x*D*Bx-x*S*By-2*y*D*Bxy)
    assert not gamma(dy)-D*(y*D*Bx-y*S*By+2*x*S*Bxy)
    print('Both orbit-space quadratures')
if __name__=='__main__':verify()
