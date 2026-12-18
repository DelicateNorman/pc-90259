"""Rational, direct two-by-two matrix checks of the determinant comparison."""
from random import Random
from flint import fmpq as Q, fmpq_mat as Mat, fmpq_mpoly_ctx
from split import base,part,ctx
if not __debug__: raise RuntimeError("enable assertions")
rng=Random(90259)
def pos():
    return Q(rng.randint(1,15),rng.randint(1,15))

def unit():
    return 1/(1+pos())

def diag(x,y):return Mat([[x,0],[0,y]])
I=diag(1,1)
qc=fmpq_mpoly_ctx.get(('a','b','t','i','j','k','m','d'))
def convert(f):return qc.from_dict(f.to_dict())

def direct(a,b,t,i,j,k,m,r):
    # Real rotation; squared sine r is rational. Use a nonsymmetric
    # similar matrix via diagonal scaling to avoid adjoining a radical.
    P=diag(i,j)
    U=Mat([[1,-r],[1,1-r]])
    V=U*diag(k,m)*U.inv()
    T=(P*V)[0,0]+(P*V)[1,1]
    d=(I-P*V).det()
    d0=(1-j*m)*(1-i*k)
    d1=(1-j*k)*(1-i*m)
    G=b*(1-b-i*j*k*m)
    D=G/(1-b)
    l=1+t
    B=b*(1-b)
    R=(I+(t*I+l*P*(I-P).inv()).inv()+(t*I+l*V*(I-V).inv()).inv()).inv()
    K=((P.inv()-V).inv()+(V.inv()-P).inv())*(B/2)
    H=(l*l*I-(I-P)*(I-V)).det()
    actual=(t*I+l*K-R).det()*4*d*H*G
    loss=l*l*B*B*H*(d-d0)*d1*(G/d-(1-b))
    return actual,loss,d,D,d0,T

F=convert(base())
coeff=[convert(part(s)) for s in range(3)]
for n in range(160):
    a=unit()*Q(191,500)
    b=a if n%8==0 else a*unit()
    t=a*(1-a)+(pos() if n%2 else 0)
    i=a if n%4==0 else a*unit()
    k=b if n%4==1 else b*unit()
    j=1-b*unit()
    m=(1-b)/j if n%10==0 else 1-(1-(1-b)/j)*unit()
    d0=(1-i*k)*(1-j*m)
    d1=(1-i*m)*(1-j*k)
    G=b*(1-b-i*j*k*m)
    D=G/(1-b)
    r=[Q(0),Q(1),unit(),unit()][n%4]
    d=d0+(D-d0)*r
    args=[a,b,t,i,j,k,m]
    actual,loss,direct_d,*_=direct(*args,(d-d0)/(d1-d0))
    assert direct_d==d and actual>=loss>=0
    f=F(*args,d)
    assert f==actual-loss
    c0,c1,c2=[f(*args,Q(0)) for f in coeff]
    assert f==b*((1-r)**2*c0+(1-r)*r*c1/(1-b)+r*r*c2/(1-b)**2)
print("160 direct rational matrices: determinant scaling, lower bound and all three coefficient weights match")
