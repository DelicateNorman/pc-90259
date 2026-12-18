"""Cross-check the low-edge proof against direct rational 6x6 projection systems."""
from flint import fmpq as Rat,fmpq_mat as Mat,fmpq_mpoly_ctx
from random import Random
import low
if not __debug__:raise RuntimeError('enable assertions')
I=Mat([[1,0],[0,1]])
Id=Mat([[int(i==j) for j in range(6)] for i in range(6)])
E,L,H=[Mat([[int(i==j+off) for j in range(2)] for i in range(6)]) for off in [0,2,4]]
def diag(a,b):return Mat([[a,0],[0,b]])
def tr(a):return a[0,0]+a[1,1]
def score(a):return a*(1-a)
def system(i,j,k,m,eta):
    # Orient the second eigensystem so that eta is the squared sine of its angle.
    P=diag(i,j)
    rot=Mat([[1,-eta],[1,1-eta]])
    Q=rot*diag(k,m)*rot.inv()
    M=diag(1-eta,eta)
    g=P*(I-P).inv()
    h=Q*(I-Q).inv()
    # Identity graph maps in a non-orthonormal rational coordinate system.
    metric=E*M*g*E.transpose()+L*M*h*L.transpose()+H*M*H.transpose()
    assert metric==metric.transpose()
    def proj(A):
        adj=A.transpose()*metric
        return A*(adj*A).inv()*adj
    ps=[proj(F) for F in [E,E-H*g,L-H*h,L,E+L+H]]
    for s,A in enumerate(ps):
        assert A*A==A and A.transpose()*metric==metric*A
        assert A*ps[s-3]==Mat(6,6)
    return ps,P,Q

ctx=fmpq_mpoly_ctx.get(('u','x','y','v','w','h'))
polys={(i,j,k):ctx.from_dict(low.goal(i,j,k).to_dict())
       for i in (0,1) for j in (0,1) for k in (False,True)}
def check(u,x,y,v,w,small):
    j,m=1/(1+x),1/(1+y)
    i,k=j*u*v,m*u*w
    r,s=u*j*m,v*w*u*j*m
    assert 0<s<r<Rat(382,1000) and 0<i<j<1 and 0<k<m<1
    eta=(i*k+j*m-r-s)/((j-i)*(m-k))
    assert 0<eta<1
    ps,P,Q=system(i,j,k,m,eta)
    poly=(sum(ps,Mat(6,6))-2*Id).charpoly()
    A=Q*P
    assert tr(A)==r+s and A.det()==r*s
    B=Q*(I-Q)*P*(I-P)
    U=tr((A-s*I)*B)/(r-s)
    V=tr(B)-U
    W=(j-i)**2*(m-k)**2*eta*(1-eta)
    T=max(score(i),score(j))*max(score(k),score(m))
    assert U<=T and V<=T
    prod=score(r)
    def correction(t,weight):
        l=1+t
        z=2*t/l
        c=(I-A).det()-(1-z)**2-W/l**2
        return weight*c-(1-z)*((z-s)*U+(z-r)*V)
    for t in [prod,Rat(1,13),Rat(1,6),Rat(1,4)]:
        expected=(1-t)**2*(t*t*I-B).det()+(1+t)**2*t*t*correction(t,t*t)
        assert (I-A).det()*poly(t)==expected

    weight=(1-v*w)*(u if small else 1)/3
    b=weight*prod**2+(1-weight)*T
    actual=3*((1+x)*(1+y))**10*(1+prod)**2*correction(prod,b)/u
    expected=polys[u*v>x,u*w>y,small](u,x,y,v,w,Rat(0))
    assert actual==expected and actual>=0
    return actual

rng=Random(414)
def inside(lo,hi):
    assert lo<hi
    return lo+(hi-lo)*Rat(rng.randint(10,90),100)
def pick(u,z,mode):
    if mode==0:return inside(0,1)
    if mode==1:return inside(0,z/u)
    return inside(z/u,1)
seen=0
for idx in range(10):
    for a,b in low.cases(idx):
        for cnt in range(8):
            h=Rat(618033989,10**9)
            rho=1-h
            u0,u1=[(0,1),(0,h),(h,2*rho),(h,2*rho),(2*rho,1),
                   (0,rho),(rho,h),(rho,h),(h,1),(h,1)][idx]
            u=inside(u0,u1)
            cut=u/rho-1
            yl,yh=[(u,1),(u,1),(cut,1),(u,cut),(u,1),
                   (0,u),(cut,u),(u-rho,cut),(u-rho,h),(h,u)][idx]
            y=inside(yl,yh)
            x=inside(u,1) if not idx else inside(max(0,u/(rho*(1+y))-1),u)
            check(u,x,y,pick(u,x,a),pick(u,y,b),idx==1)
            seen+=1
print(seen,"weighted rational six-spaces; 4 sextic comparisons each; all normalized polynomial tests match")
