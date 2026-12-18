"""Compare the square subtraction to direct rational 2x2 matrices."""
from random import Random
from flint import fmpq as Q, fmpq_mat as Mat, fmpq_mpoly_ctx
import high

if not __debug__: raise RuntimeError("enable assertions")
rng=Random(83117)
def unit():
    return Q(rng.randint(1,49),50)

def diag(x,y):return Mat([[x,0],[0,y]])
I=diag(1,1)
qc=fmpq_mpoly_ctx.get(('a','b','t','i','j','k','m','d','z'))
def convert(f):return qc.from_dict(f.to_dict())
E0,E1=map(convert,high.pieces())

def direct(a,b,t,i,j,k,m,r):
    # r is the squared sine; use a simultaneous similarity to keep rational entries.
    P=diag(i,j)
    U=Mat([[1,-r],[1,1-r]])
    V=U*diag(k,m)*U.inv()
    d=(I-P*V).det()
    u=(I-P).det()
    v=(I-V).det()
    B=b*(1-b)
    l=1+t
    g=(I-P).inv()-I
    J=(I-V).inv()
    R=(I+(t*I+l*g).inv()+(t*I+l*(J-I)).inv()).inv()
    H=(l*l*I-(I-P)*(I-V)).det()
    def residual(s):
        C=(1+s)**2
        L=t*I+l*B*(s*s*g+J)/C
        exact=(L-R).det()*C*C*u*v*H*d
        loss=l*l*B*B*H*((g*s-J).det()*u*v)**2
        assert exact>=loss>=0
        return (exact-loss)/C
    e,f,h=[residual(s) for s in (0,1,2)]
    g2=(e-2*f+h)/2
    g1=(f-e-g2)/2
    for z in (Q(1,19),Q(19,2),unit()):
        assert residual(z)==e+2*g1*z+g2*z*z
    args=[a,b,t,i,j,k,m,d,Q(0)]
    assert E0(*args)*u*l**2==e
    assert E1(*args)*u*v*d*l**4*B==e*g2-g1*g1

for case in range(200):
    a=Q(191,500)*unit()
    b=a if case%9==0 else a*unit()
    t=a*(1-a)+(unit() if case%4 else 0)
    m=1-b*unit()
    n=(1-b)/m
    j=n+(1-n)*unit()
    k=b if case%7==0 else b*unit()
    if case%2:
        i=n+(j-n)*unit()
    else:
        i=1-a+(n+a-1)*unit()
    if case%5==0:i=n
    if case%17==0:i=j
    lo=(1-i*k)*(1-j*m)
    opp=(1-i*m)*(1-j*k)
    top=min(opp,b*(1-b-i*j*k*m)/(1-b))
    assert lo<=top
    r=[Q(0),Q(1),unit()][case%3]
    s=r*(top-lo)/(opp-lo) if opp!=lo else Q(0)
    direct(a,b,t,i,j,k,m,s)
print("200 exact matrix pairs, six ratios each, both orientations and transition i=n: square and two sign polynomials agree")
