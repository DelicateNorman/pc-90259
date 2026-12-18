"""Sign certificate for the average of two parallel sums. See split.md."""
from flint import fmpz_mpoly_ctx

ctx=fmpz_mpoly_ctx.get(('a','b','t','i','j','k','m','d'))
a,b,t,i,j,k,m,d=ctx.gens()
def calc(X,Y,p,q,d,t,alpha,beta):
 # alpha, beta are twice the weights. X=trP, Y=trQ, p=detP, q=detQ, 2K=alpha Kq+beta Kp
 T=1-d+p*q
 l=1+t
 dp=t*t+t*X+p;dq=t*t+t*Y+q
 H=l**4-l*l*(2-X-Y+T)+(1-X+p)*(1-Y+q)
 tr=alpha*(Y-q*X)+beta*(X-p*Y)
 dk=alpha**2*q+beta**2*p+alpha*beta*(X*Y-T)
 # tr((adjP+tI)*(Q-q adjP))
 PK=alpha*(X*Y-T-q*(X*X-2*p)+t*(Y-q*X))+beta*(2*p-p*T+t*(X-p*Y))
 QK=beta*(X*Y-T-p*(Y*Y-2*q)+t*(X-p*Y))+alpha*(2*q-q*T+t*(Y-q*X))
 trR=l*((X+2*t)*dq+(Y+2*t)*dp)-2*dp*dq
 mix=l*(dq*PK+dp*QK)-tr*dp*dq
 return H*(4*t*t*d+2*t*l*tr+l*l*dk)-4*d*t*trR-2*l*mix+4*d*dp*dq
def base():
 X=i+j;Y=k+m;p=i*j;q=k*m
 B=b*(1-b);l=1+t
 H=l**4-l*l*(3-X-Y+p*q-d)+(1-X+p)*(1-Y+q)
 d0=(1-j*m)*(1-i*k);d1=(1-j*k)*(1-i*m)
 # dmax=g/u
 g=b*(1-b-p*q);u=1-b
 F=calc(X,Y,p,q,d,t,B,B)*g+l*l*B*B*H*(d-d0)*(d1*u-g)
 return F
def part(which):
 p=i*j*k*m;d0=(1-j*m)*(1-i*k);g=b*(1-b-p);u=1-b
 f=base()
 assert f.degrees()[7]==2
 f0=f.subs({'d':0})
 f2=f.derivative('d').derivative('d')//2
 f1=f.derivative('d').subs({'d':0})
 fs=[(f0+d0*f1+d0*d0*f2),2*f0*u+(u*d0+g)*f1+2*d0*g*f2,f0*u*u+g*u*f1+g*g*f2]
 term=fs[which]
 assert not term%b
 return term//b
def sub(f,x,y,z=1):
 # Taylor coefficients in x by successive exact differentiated quotients.
 n=int(f.degrees()[ctx.gens().index(x)])
 a=0
 for k in range(n+1):
  term=f.subs({str(x):0})
  a+=term*(y**k)*(z**(n-k))
  if k!=n:f=f.derivative(str(x))//(k+1)
 return a

def steps():
 return [(m,j+(1-b)*m,j*(1+m)),(j,1+(1-b)*j,1+j),(k,b*k,1+k),
         (i,a*i,1+i),(t,a*(1-a)+t,1),(b,a*b,1+b),(a,191*a,500*(1+a))]
def prove(f):
 for x,y,z in steps():
  f=sub(f,x,y,z)
 assert len(f)>0 and all(f.coefficient(r)>0 for r in range(len(f)))
 return len(f),f.degrees()
if __name__=='__main__':
 if not __debug__: raise RuntimeError('enable assertions')
 for r in range(3):
  count,degrees=prove(part(r))
  print("row",r,"positive terms",count,"degrees",degrees,flush=True)
