"""Exact positivity certificate for the low middle edge. See low_signs.md."""
from flint import fmpz_mpoly_ctx
from math import isqrt
ctx=fmpz_mpoly_ctx.get(('u','x','y','v','w','h'))
u,x,y,v,w,h=ctx.gens()
rel=h*h+h-1
def goal(m1=0,m2=0,small=False):
 L=(1+x)*(1+y);q=v*w;H=L*L+u*(L-u);I=L*L-u*(L-u);G=2*L*(L-u)
 W=(1-u)*(1-u*q)*(1-v)*(1-w)
 J=(x-u*v)*(y-u*w)*(1+q)+w*(x-u*v)*(1+u*v)+v*(y-u*w)*(1+u*w)+2*u*q
 D=(1-q)*(L+u)-(1+u*v)*(1+y)-(1+u*w)*(1+x)+v*(1+u*w)*(1+y)+w*(1+u*v)*(1+x)+W
 K=(4*(L-u)-W)*L**4-((1+q)*L-u*q)*H**2
 A=x if m1==0 else u*v*(1+x-u*v)
 B=y if m2==0 else u*w*(1+y-u*w)
 e=u if small else 1
 return K*((3-e*(1-q))*A*B*L**2+e*(1-q)*u*u*(L-u)**2)-3*u*L**3*I*((G-H)*J+H*D)
def deg(f,z):return int(f.degrees()[ctx.gens().index(z)])

def sub(f,z,Y,Z=1):
 n=deg(f,z);val=0
 for k0 in range(n+1):
  t=Y**k0
  if not isinstance(t,int) and deg(t,h)>=2:t=t%rel
  val+=f.subs({str(z):0})*(t*Z**(n-k0))
  if k0<n:f=f.derivative(str(z))//(k0+1)
 if deg(val,h)==2:
  val-=rel*(val.derivative('h').derivative('h')//2)
 assert deg(val,h)<=1
 return val

rho=1-h
crit=(2+h)*u-1
# intervals for u; y bounds; whether x has lower limit
regions=[(0,1,u,1,False),(0,h,u,1,False),(h,2*rho,crit,1,False),
         (h,2*rho,u,crit,True),(2*rho,1,u,1,True),
         (0,rho,0,u,False),(rho,h,crit,u,False),(rho,h,u-rho,crit,True),(h,1,u-rho,h,True),(h,1,h,u,True)]
def region(idx,c1,c2):
 # 0 for large, 1 for small low, 2 for small high
 f=goal(int(c1==2),int(c2==2),idx==1)
 for a,z,l in [(v,x,c1),(w,y,c2)]:
  if l==0:f=sub(f,a,a,1+a)
  elif l==1:f=sub(f,a,z*a,u*(1+a))
  else:f=sub(f,a,z+u*a,u*(1+a))
 lo,hi,yl,yh,cond=regions[idx]
 if cond:f=sub(f,x,crit-y+u*x*(1+y),(1+x)*(1+y))
 elif c1==0:f=sub(f,x,u+x,1+x)
 else:f=sub(f,x,u*x,1+x)
 f=sub(f,y,yl+yh*y,1+y)
 f=sub(f,u,lo+hi*u,1+u)
 return f

def cases(idx):
 if idx==0:return [(0,0)]
 if idx<5:return [(1,0),(2,0)]
 return [(i,j) for i in [1,2] for j in [1,2]]

def signs(f):
 # Bound h=(sqrt(5)-1)/2 at both endpoints of a rational interval.
 assert deg(f,h)<=1
 n=10**85
 s=isqrt(5*n*n)
 A=f.subs({'h':0});B=f.derivative('h')
 g=2*n*A+(s-n)*B
 for test in (g,g+B):
  assert len(test)>0 and all(test.coefficient(ix)>0 for ix in range(len(test)))
 assert len(g)==len(g+B)
 return len(g)
if __name__=='__main__':
 if not __debug__: raise RuntimeError("enable assertions")
 counts=[]
 for idx in range(len(regions)):
  for c1,c2 in cases(idx):
   f=region(idx,c1,c2)
   if idx in (0,4,8,9):f=f*(1+v)*(1+w)
   cnt=signs(f)
   counts.append(cnt)
   print("region",idx,"choices",c1,c2,"positive terms",cnt,flush=True)
 print(len(counts),"groups;",sum(counts),"positive terms")
