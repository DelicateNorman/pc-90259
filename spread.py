"""Check all singular-channel comparisons symbolically, including endpoint directions."""
from sympy import Matrix,eye,symbols,factor,cancel
if not __debug__: raise RuntimeError("enable assertions")
t,b,c,s=symbols("t b c s")
l=1+t
D=(1-s*s)*(l*l-s*s)
J=Matrix([[0,s],[s,0]])
Q=((eye(2)+J).inv()-l*(l*eye(2)-J).inv())/(l+1)
assert all(cancel(x)==0 for x in (D*Q-Matrix([[t*s*s,-s*(l-s*s)],[-s*(l-s*s),t*s*s]])))
lo=lambda x:(1+x)*(l-x)
hi=lambda x:(1-x)*(l+x)
for r in (1/lo(s),1/hi(s)):
    assert cancel((Q+r*J).det())==0
assert cancel(lo(b)-hi(c)-(b+c)*(t-b+c))==0
assert cancel(lo(b)-1-((1+b)*t-b*b))==0
assert cancel(lo(s)-hi(s)-2*t*s)==0
assert cancel(hi(c)-hi(b)-(b-c)*(b+c+t))==0
print("direct inverse, both singular 2x2 endpoints and spread comparison verified")
