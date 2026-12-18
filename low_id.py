"""Independent SymPy check of the two characteristic-polynomial identities."""
from sympy import symbols,cancel,factor,Matrix,eye,prod
if not __debug__:raise RuntimeError("enable assertions")
r,s,X,Y,p,t=symbols("r s X Y p t")
q=r*s/p
u=1-X+p
v=1-Y+q
d=(1-r)*(1-s)
c=[p,d,q,v/d,u/d]
A=sum(c[i]*(1-c[i-3]) for i in range(5))
B=sum(c[i]*(1-c[i])*c[i-3]*c[i-2] for i in range(5))
E=prod(c)
W=(r+s)*(X*Y-r-s)-p*Y**2-q*X**2+4*p*q
pi=(r*X-p*Y)/(r-s)
kappa=X-pi
z=pi*kappa-p
assert not cancel((r-s)**2*z-p*W)
# P after a diagonal similarity, retaining just the product of the off-diagonal entries.
P=Matrix([[pi,1],[z,kappa]])
D=Matrix.diag(r,s)
K=D-D*P.adjugate()*D/p
C=(K*(eye(2)-P)).applyfunc(cancel)
J=(1-X)*(1-Y)*(r+s)+q*(1-X)*X+p*(1-Y)*Y+2*p*q
U,V=C[0,0],C[1,1]
assert not cancel(U+V-J)
assert not cancel((r-s)*U-r*((r-s)*(1+r)-r*(X+Y)+p*Y+q*X+W))
assert not cancel(C.det()-d*E)
assert not cancel(d*B-((1-s)*U+(1-r)*V-d*E))
assert not cancel(d*(1-A+B+E)-W)
print("matrix entries, trace, determinant, invariant B, orientation deficit: exact")

# Compare the full sextic symbolically after the separately checked trace substitutions.
U,V,E0,W0=symbols('U V E0 W0')
dB=(1-s)*U+(1-r)*V-E0
dA=d+dB+E0-W0
full=d*(t**6+2*t**5)+dA*t**4-dB*t*t+(1-2*t)*E0
l=1+t
g=2*t/l
cost=(1-r)*(1-s)-(1-g)**2-W0/l**2
rhs=(1-g)*((g-s)*U+(g-r)*V)
reduced=(1-t)**2*(t**4-(U+V)*t*t+E0)+l*l*t*t*(t*t*cost-rhs)
assert not cancel(full-reduced)
print("residual identity: all coefficients of the sextic match")
