"""Independent spot checks of the rational substitutions, modulo a splitting prime."""
from sympy.ntheory.residue_ntheory import sqrt_mod
from random import Random
import low

if not __debug__:raise RuntimeError("enable assertions")
p=1000000009
roots=[(int(r)-1)*pow(2,-1,p)%p for r in sqrt_mod(5,p,all_roots=True)]
assert len(roots)==2 and all((h*h+h-1)%p==0 for h in roots)
rng=Random(71173)
def div(x,y):return x*pow(y,-1,p)%p
def interp(l,h,t):return div(l+h*t,1+t)

def check(f,idx,cv,cw,degree,h):
    # Construct nested intervals from the outside, reversing the expansion order.
    rho=(1-h)%p
    a,b,c,d,e=[rng.randrange(1,5) for _ in range(5)]
    U=[(0,1),(0,h),(h,2*rho),(h,2*rho),(2*rho,1),
       (0,rho),(rho,h),(rho,h),(h,1),(h,1)][idx]
    u=interp(*U,a)
    cut=(div(u,rho)-1)%p
    Y=[(u,1),(u,1),(cut,1),(u,cut),(u,1),(0,u),
       (cut,u),(u-rho,cut),(u-rho,h),(h,u)][idx]
    y=interp(*Y,c)
    xl=div(cut-y,1+y) if idx in (3,4,7,8,9) else 0
    x=interp(xl,u,b) if idx else interp(u,1,b)
    def inner(k,t,g):
        bnd=div(g,u)
        return interp(*[(0,1),(0,bnd),(bnd,1)][k],t)
    v,w=inner(cv,d,x),inner(cw,e,y)
    j=div(1,1+x)
    m=div(1,1+y)
    i,k,r=u*v*j%p,u*w*m%p,u*j*m%p
    s=r*v*w%p

    score=lambda t:t*(1-t)%p
    T=score(i if cv==2 else j)*score(k if cw==2 else m)%p
    # Use the middle singular-vector coordinates, not the polynomial in low.py.
    pi=div(r*(i+j)-i*j*(k+m),r-s)
    chi=div(r*(k+m)-k*m*(i+j),r-s)
    H=div((j-pi)*(pi-i),i*j)
    Z=r*((1-pi)*(1-chi)-s*H)%p
    Z2=s*((1-i-j+pi)*(1-k-m+chi)-r*H)%p
    W=H*(r-s)**2%p
    B=score(r)
    g=div(2*B,1+B)
    cost=((1-r)*(1-s)-(1-g)**2-div(W,(1+B)**2))%p
    theta=div((1-v*w)*(u if idx==1 else 1),3)
    residue=(cost*(T*(1-theta)+B*B*theta)-(1-g)*((g-s)*Z+(g-r)*Z2))%p
    expected=div(3*((1+x)*(1+y))**10*(1+B)**2*residue,u)
    scales={'u':1+a,'y':1+c,'x':(1+b)*(1+y if idx in (3,4,7,8,9) else 1),
            'v':(1+d)*(u if cv else 1),'w':(1+e)*(u if cw else 1)}
    for key,base in scales.items():expected=expected*pow(base,degree[key],p)%p
    actual=int(f(a,b,c,d,e,h))%p
    assert expected==actual and actual!=0,(idx,cv,cw)
    assert expected*pow(1+a,-1,p)%p!=actual  # one missing denominator factor

saved=low.sub
degrees={}
def observe(f,z,Y,Z=1):
    degrees[str(z)]=low.deg(f,z)
    return saved(f,z,Y,Z)

if __name__=='__main__':
    low.sub=observe
    count=0
    for idx in range(10):
        for cv,cw in low.cases(idx):
            f=low.region(idx,cv,cw)
            for h in roots:
                check(f,idx,cv,cw,degrees,h)
                count+=1
        print(idx,count,"checks, cumulative",flush=True)
    print(count,"comparisons to the middle singular frames modulo",p,"matched; missing-factor controls distinguished")
