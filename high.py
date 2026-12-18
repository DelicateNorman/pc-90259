"""Sign certificate when one matrix is high throughout. See high.md.
z is the indeterminate lambda, not the vector. gx and hy multiply g and I+h.
"""
from flint import fmpz_mpoly_ctx
ctx=fmpz_mpoly_ctx.get(('a','b','t','i','j','k','m','d','z'))
a,b,t,i,j,k,m,d,z=ctx.gens()
def sub(f,x,y,v=1):
 n=int(f.degrees()[ctx.gens().index(x)])
 a0=0
 for ix in range(n+1):
  term=f.subs({str(x):0})
  a0+=term*y**ix*v**(n-ix)
  if ix!=n:f=f.derivative(str(x))//(ix+1)
 return a0
def gen(gx,hy,r):
 X=i+j;Y=k+m;p=i*j;q=k*m
 T=1-d+p*q;u=1-X+p;v=1-Y+q
 l=1+t;dp=t*t+t*X+p;dq=t*t+t*Y+q
 H=l**4-l*l*(2-X-Y+T)+u*v
 tr=gx*v*(X-2*p)+hy*u*(2-Y)
 dk=gx**2*v*p+hy**2*u+gx*hy*(d-u-p*v)
 PK=gx*v*(p*(2-X)+t*(X-2*p))+hy*u*(X-T+t*(2-Y))
 QK=gx*v*(X*Y-T-p*Y+t*(X-2*p))+hy*u*(2*q+(1-Y)*Y+t*(2-Y))
 trR=l*((X+2*t)*dq+(Y+2*t)*dp)-2*dp*dq
 mix=l*(dq*PK+dp*QK)-tr*dp*dq
 return H*(t*t*u*v*r*r+t*l*tr*r+l*l*dk)-u*v*t*trR*r*r-l*mix*r+u*v*dp*dq*r*r
def base():
 B=b*(1-b)
 return gen(B*z*z,B,(1+z)**2)
def algebra():
 X=i+j;Y=k+m;p=i*j;q=k*m
 bp=1-X+p;bq=1-Y+q
 B=b*(1-b);l=1+t
 H=l**4-l*l*(3-X-Y+p*q-d)+bp*bq
 F=d*base()-l*l*B*B*H*(p*bq*z*z-(d-bp-p*bq)*z+bp)**2
 assert not F%(1+z)**2
 F=F//(1+z)**2
 q0=F.subs({'z':0})
 q1=F.derivative('z').subs({'z':0})//2
 q2=F.derivative('z').derivative('z')//2
 assert F==q0+2*z*q1+z*z*q2
 disc=q0*q2-q1*q1
 return q0,q1,q2,disc
def pieces():
 bp=(1-i)*(1-j);bq=(1-k)*(1-m);l=1+t;B=b*(1-b)
 q0,q1,q2,disc=algebra()
 assert not q0%(bp*l**2) and not disc%(bp*bq*d*l**4*B)
 return q0//(bp*l**2), disc//(bp*bq*d*l**4*B)
def deg(f,x):return int(f.degrees()[ctx.gens().index(x)])
def prep(f,side,idx):
 lo=(1-i*k)*(1-j*m)
 hi=b*(1-b-i*j*k*m) if side==0 else (1-i*m)*(1-j*k)
 h=1-b if side==0 else 1
 p=sub(f,d,lo+hi*d,1+h*d)
 for u in range(idx):p=p.derivative("d")//(u+1)
 p=p.subs({'d':0})
 for x,y,v in [(i,(1-a)*m+i*(1-b) if side==0 else 1-b+i*j*m,m*(1+i)),
               (j,1-b+j*m,m*(1+j)),(m,1-b+m,1+m),(k,b*k,1+k)]:
  p=sub(p,x,y,v)
 return p
def evaluate(f,ex):
 for k0 in range(ex):f=f.derivative('t')//(k0+1)
 for x,y,v in [(t,a*(1-a),1),(b,a*b,1+b),(a,191*a,500*(1+a))]:
  f=sub(f,x,y,v)


 if any(f.coefficient(k0)<0 for k0 in range(len(f))):
  raise ArithmeticError("negative coefficient")
 return len(f)
if __name__=='__main__':
 if not __debug__:raise RuntimeError("enable assertions")
 for idx,f in enumerate(pieces()):
  for side in [0,1]:
   for r in range(deg(f,d)+1):
    x=prep(f,side,r)
    counts=[evaluate(x,ex) for ex in range(deg(x,t)+1)]
    assert counts[0]>0
    print(["constant","determinant"][idx],"region",side,"d power",r,
          "positive coefficients",sum(counts),flush=True)
