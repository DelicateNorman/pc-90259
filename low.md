# The low middle edge

Consider five rank-two sites in the transverse graph with chord order $E,U,W,L,Z$. Use $T_i$ for squared scores as in [the plane comparison](planes.md). Assume edge 1 is low (both squared cosines at most $1/2$), edges 0 and 2 split, and
$$
 T_1\le t=M<\sqrt5-2.
$$
We prove $V\le t$. This section uses the [five determinant theorem and second eigenvalue bound](https://github.com/DelicateNorman/kcbs-six/blob/7ac32c171156939d5bd44d5569258475595ea216/invariants.md). When the system is a sum of two qutrits the result follows already by the two-ray comparison on each summand; assume otherwise.

## Two matrices in the middle singular bases

Take orthonormal frames on $U,W$ with overlap $\sqrt D$, where $D=\operatorname{diag}(r,s)$ and $0<s<r\le1/2$. We can use strictly positive cosines by graph approximation, and the repeated case would give commuting graph data by the orientation identity. Let $P,Q$ be the complements of the endpoint overlap forms: on $U$ take the compression of $I-E$ and on $W$ that of $I-L$. Thus they have eigenvalues $i\le j$ and $k\le m$, respectively, with $i,k<1/2<j,m$. All these values are in $(0,1)$. Write
$$
 X=\operatorname{tr}P,\quad Y=\operatorname{tr}Q,\quad p=\det P,\quad q=\det Q,\quad
 U_0=\det(I-P),\quad V_0=\det(I-Q).
$$
The middle components of the two frames, in the two-space perpendicular to $E,L$, are square matrices $A_0,B_0$ with $A_0^*A_0=P$, $B_0^*B_0=Q$ and $A_0^*B_0=\sqrt D$. Hence
$$
 Q=\sqrt D\,P^{-1}\sqrt D,\qquad P=\sqrt D\,Q^{-1}\sqrt D,\qquad pq=rs.
$$

By polar decomposition $D$ is unitarily similar to $P^{1/2}Q'P^{1/2}$ where $Q'$ is unitarily equivalent to $Q$ (use $\sqrt D=P^{1/2}OQ^{1/2}$, $Q'=OQO^*$). Hence $\max(im,jk)\le r\le jm$, and $r+s$ is the trace of that product. Define
$$
 W=(jm+ik-r-s)(r+s-im-jk)
   =(jm-r)(1-ik/r)(r-im)(1-jk/r).
$$
The first expression is the squared product of the two eigenvalue gaps times the squared sine and squared cosine of the relative angle. The orientation identity in the five determinant theorem gives $W=d\Delta$ where $d=(1-r)(1-s)$. In particular $0\le W\le(1-r)(r-s)$ since $im\ge s$.

## The two diagonal bounds

Let $f(z)=z(1-z)$, $K=\sqrt D(I-Q)\sqrt D$, $N=K(I-P)$, and denote the diagonal entries of $N$ by $U_r,U_s$. The matrix $N$ is similar to a positive semidefinite matrix with eigenvalues at most $T_0 T_2$: $K=P^{1/2}O f(Q)O^*P^{1/2}\preceq T_2 P$, so conjugate $K$ by $(I-P)^{1/2}$. Since $N$ need not itself be Hermitian, we check its diagonal **separately**.

We have $K=qP+(1-Y)D$ by the two-by-two inverse formula. For $\pi=P_{11}$ this gives
$$
 U_r=q f(P)_{11}+(1-Y)r(1-\pi).
$$
If $Y\ge1$, use $D\succeq kP$ and $f(P)_{11}\le\pi(1-\pi)$ to obtain $U_r\le [q+(1-Y)k]f(P)_{11}\le T_2T_0$. The same proof works for $U_s$.

If $X\ge1$, interchange $P,Q$. This does not change either diagonal: the diagonal of $\sqrt D(I-Q)\sqrt D(I-P)$ is conjugated under interchange and is real by the formula above. Finally if both traces are below one, write $\kappa=P_{22}$ and $h=P_{12}$. Since $mP-D\succeq0$ and $\kappa\le1-\pi$, we have
$$
 (m\pi-r)m(1-\pi)\ \ge\ (m\pi-r)(m\kappa-s)\ \ge\ m^2 |h|^2.
$$
So $r(1-\pi)\le m f(P)_{11}$ and $U_r\le [q+(1-Y)m] f(P)_{11}\le T_2T_0$. Again exchange the coordinates for $U_s$. In every case
$$
 U_r,U_s\le T_0T_2\le t^2,\qquad \det(t^2 I-N)\ge0. \tag{7}
$$

## The sextic with the exterior product removed

Write $p_6(t)=t^6+2t^5+\mathcal A t^4-\mathcal B t^2+(1-2t)\mathcal P$ for the shifted characteristic polynomial. Its five invariant coordinates are
$$
 (c_0,c_1,c_2,c_3,c_4)=(p,d,q,V_0/d,U_0/d),
$$
using the adjacent determinant products at edges 0 and 2. We have
$$
 \det N=d\mathcal P,\qquad
 d\mathcal B=(1-s)U_r+(1-r)U_s-\det N,\qquad
 d(1-\mathcal A+\mathcal B+\mathcal P)=W.
$$
For the second identity, $J=U_r+U_s=\operatorname{tr}(f(P)Of(Q)O^*)$ equals
$$
 J=(1-X)(1-Y)(r+s)+q(1-X)X+p(1-Y)Y+2pq.
$$
Substitute $Q=\sqrt D P^{-1}\sqrt D$ in the diagonal formulas to get
$$
 (r-s)U_r=r[(r-s)(1+r)-r(X+Y)+pY+qX+W].
$$
Indeed $(r-s)\pi=rX-pY$ and $(r-s)^2|h|^2=pW$. Together these formulas give $sU_r+rU_s=pq(2+r+s-X-Y)$; substitution into $\mathcal B=\sum c_i(1-c_i)c_{i+2}c_{i+3}$ gives the identity. [low_id.py](low_id.py) checks these expansions independently.

For $\ell=1+t$, $\gamma=2t/\ell$ set
$$
 C(\gamma)=d-(1-\gamma)^2-W(1-\gamma/2)^2,\qquad
 H(\gamma)=(1-\gamma)[(\gamma-s)U_r+(\gamma-r)U_s].
$$

Collecting powers of $t$ now yields
$$
 d\,p_6(t)=(1-t)^2\det(t^2 I-N)+\ell^2 t^2[t^2 C(\gamma)-H(\gamma)]. \tag{8}
$$
Here $b=r(1-r)=T_1\le t<\sqrt5-2$ so $r<\rho=(3-\sqrt5)/2$ and $r\le g=2b/(1+b)\le\gamma<1/2$. The first inequality uses $(1-r)(2-r)\ge1$. Hold $t$ fixed. For $g\le z\le\gamma$,
$$
 \begin{aligned}
 C(z)-H(z)/t^2={}&(1-z)(z-s)(1-U_r/t^2)\\
 &+(1-z)(z-r)(1-U_s/t^2)\\
 &+(z-r)(z-s)-W(1-z/2)^2 .
 \end{aligned}
$$
All four terms are nondecreasing by (7). Also $C(g)\ge0$: in the same expansion with both diagonal entries replaced by zero the first term alone covers the subtracted term, since $W\le(1-r)(r-s)$ and $1-g=(1-b^2)/(1+b)^2\ge(1-r)/(1+b)^2$.

The [scalar certificate](low_signs.md) proves
$$
 C(g)\big[(1-\theta)T_0 T_2+\theta b^2\big]\ge H(g) \tag{9}
$$
with a specified weight $0\le\theta\le1$ at each point. Both terms being averaged are at most $t^2$. This proves the last bracket of (8) nonnegative, hence $p_6(M)\ge0$. The second eigenvalue bound in the cited theorem gives $V\le M$, as required.
