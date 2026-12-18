"""Numerical control for the all-plane corollary, using the original six-space frames."""
import numpy as np
from numpy.linalg import inv,eigvalsh,norm,qr,svd
if not __debug__:raise RuntimeError("enable assertions")
rng=np.random.default_rng(164227)
E,L,H=np.split(np.eye(6),3,axis=1)
I=np.eye(2)
def unitary():
    return qr(rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)))[0]
def gram():
    return unitary()@np.diag(np.exp(rng.uniform(-3,3,2)))@unitary()
seen=allfive=0
for n in range(700):
    a,b=gram(),gram()
    fs=[E,qr(E-H@a.conj().T)[0],qr(L-H@b.conj().T)[0],L,qr(E@a+L@b+H)[0]]
    ps=[f@f.conj().T for f in fs]
    T=np.array([norm(p@ps[i-4]-ps[i-4]@p,2)**2 for i,p in enumerate(ps)])
    split=[]
    for i,f in enumerate(fs):
        s=svd(f.conj().T@fs[i-4],compute_uv=False)**2
        split.append(s[0]>.5>s[1])
    order=list(range(5))
    u=T.argmax()
    order=order[u+1:]+order[:u+1]
    if T[order[0]]>T[order[3]]: order=order[:4][::-1]+order[4:]
    T=T[order]
    assert T[-1]>=T.max() and T[3]>=T[0]
    if not all(split[k] for k in order[:3]):continue
    seen+=1
    allfive+=int(all(split))
    t=np.sqrt(max(T*np.roll(T,2)))
    assert eigvalsh(sum(ps))[-1]-2<=t+1e-11
    # Reconstruct the ordered graph from the first four frames.
    h=order[0] if (order[1]-order[0])%5==1 else (order[0]+1)%5
    e,u,w,l,z=[fs[(h+i*(order[1]-order[0]))%5] for i in range(5)]
    mid=qr(np.column_stack([e,l]),mode="complete")[0][:,4:]
    def param(v,p):
        Y=mid.conj().T@v@inv(p.conj().T@v)
        return Y@Y.conj().T
    g,h=param(u,e),param(w,l)
    D=I+g+h
    P,Q=I-inv(I+g),I-inv(I+h)
    Kp,Kq=inv(inv(P)-Q),inv(inv(Q)-P)
    for K,J,score in [(Kp,g,T[4]),(Kq,h,T[3])]:
        assert norm(K-J+J@inv(D)@J)<2e-8
        assert eigvalsh(score*D-K)[0]>-2e-8
    R=inv(I+inv(t*I+(1+t)*g)+inv(t*I+(1+t)*h))
    B=max(T[1:3])
    if t<np.sqrt(5)-2:
        assert eigvalsh(t*I+(1+t)*B*(Kp+Kq)/2-R)[0]>-1e-9
print("700 complex five-plane systems;",seen,"canonical triples;",allfive,"all split")
