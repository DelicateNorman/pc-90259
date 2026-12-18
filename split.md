# The two outer spectra cannot both split

Use the [mixed-sector notation and reductions](https://github.com/DelicateNorman/kcbs-six/blob/7ac32c171156939d5bd44d5569258475595ea216/sector.md) for PC-90259. In particular $t=M$, $\ell=1+t$, $A=a(1-a)<t$, $B=b(1-b)$, $0<b\le a<(3-\sqrt5)/2$, and $\mu_+\ge1-b$ is the upper eigenvalue of $PQ$. Write $X=\operatorname{tr}P$, $Y=\operatorname{tr}Q$, $p=\det P$, $q=\det Q$.

Suppose the two outer matrices $P,Q$ have spectra $(i,j),(k,m)$, with $i\le a$, $k\le b$ and $j,m$ high. Then $jm\ge\mu_+\ge1-b$. We claim that
$$
 R=\left(\ell[(P+tI)^{-1}+(Q+tI)^{-1}]-I\right)^{-1}\preceq tI+\ell K,\quad
 K=\tfrac B2(K_p+K_q),
$$
where $K_p=(P^{-1}-Q)^{-1}$ and $K_q=(Q^{-1}-P)^{-1}$. This $R$ equals the one in the inverse test since $P=g(I+g)^{-1}$ and similarly for $Q$.

Indeed, $K_p=(g^{-1}+(I+h)^{-1})^{-1}$ is a parallel sum. Its expectation on $z$ is bounded above by $u(1+v)/D=D x(1-x)$: in the minimization over decompositions of $z$ into two vectors, take scalar multiples of $z$. Similarly $z^*K_qz\le D y(1-y)$. Hence the claim rules out strict violation, since $z^*Kz\le B D x(1-x)=t^2D$. We prove the matrix claim next.

## Determinant and orientation

Set $T=\operatorname{tr}(PQ)$,
$$
 d=1-T+pq,\quad d_0=(1-jm)(1-ik),\quad d_1=(1-jk)(1-im),
 \qquad u_0=1-b,\quad G=b(1-b-pq).
$$
The possible traces range from $jk+im$ to $jm+ik$ by unitary rotation, so $d_0\le d\le d_1$. In fact $d\le D_*=G/u_0<d_1$. The first comparison follows from $(u_0-\mu_-)(u_0-\mu_+)\le0$, since $\mu_-\le k\le b$. The second follows by taking the opposite alignment, where both $jk,im$ are smaller than $u_0$. All of $d,d_0,G$ are positive for the finite positive definite Grams in use.

Write $\operatorname{adj}$ for the adjugate. Then
$$
 dK_p=P-p\operatorname{adj}Q,\qquad
 dK_q=Q-q\operatorname{adj}P.
$$
Set $S=2dK=B(dK_p+dK_q)$ and $W=(d-d_0)(d_1-d)$. Expansion of the two-by-two determinant gives
$$
 \det S=B^2\left[d(p+q+XY-T)+W\right],
 \qquad W=T(XY-T)-qX^2-pY^2+4pq .
$$
In particular the noncommuting contribution has a positive sign.

Let $d_p=t^2+tX+p$ and $d_q=t^2+tY+q$, $C=d_pd_q R^{-1}$ and
$$
 H=d_p d_q\det(R^{-1})=\ell^4-\ell^2(2-X-Y+T)+(1-X+p)(1-Y+q)>0.
$$
The last identity follows by multiplying $R^{-1}$ on the left by $P+tI$ and on the right by $Q+tI$. With $L=tI+\ell K$, use $\det(L-R)=\det L+\det R(1-\operatorname{tr}(R^{-1}L))$. This yields
$$
 4dH\det(L-R)=F(d)+\ell^2 H B^2 W/d,
$$
where
$$
 \begin{aligned}
 F(d)={}&H[4t^2d+2t\ell\operatorname{tr}S+\ell^2B^2(p+q+XY-T)]\\
 &-4dt\operatorname{tr}C-2\ell\operatorname{tr}(CS)+4d d_p d_q.
 \end{aligned}
$$
All traces here are evaluated using $T=1-d+pq$, the displayed formula for $S$, and $C=\ell[d_q(\operatorname{adj}P+tI)+d_p(\operatorname{adj}Q+tI)]-d_pd_q I$.

Since $(d_1-d)/d\ge(d_1-D_*)/D_*$, a lower bound for $4dHG\det(L-R)$ is the quadratic
$$
 \Phi(d)=G F(d)+\ell^2 H B^2(d-d_0)(d_1u_0-G).
$$

## Integer certificate

Write $\Phi=f_0+f_1 d+f_2 d^2$. The three polynomials checked are
$$
 \frac{f_0+d_0 f_1+d_0^2 f_2}{b},\qquad
 \frac{2u_0f_0+(u_0d_0+G)f_1+2d_0G f_2}{b},\qquad
 \frac{u_0^2 f_0+u_0G f_1+G^2 f_2}{b}.
$$
They are the coefficients in $s$ of $(1+s u_0)^2\Phi((d_0+sG)/(1+s u_0))/b$. Use the following substitutions **in order**, reusing each variable name for a positive variable on the right:
$$
 \begin{aligned}
 m&\gets [j+(1-b)m]/[j(1+m)], & j&\gets[1+(1-b)j]/(1+j),\\
 k&\gets bk/(1+k), & i&\gets ai/(1+i),\\
 t&\gets a(1-a)+t, & b&\gets ab/(1+b),\\
 a&\gets 191 a/[500(1+a)] .
 \end{aligned}
$$
At each step clear the denominator to the current degree in that variable. The ranges cover the interior: $1-b<j<1$, $(1-b)/j<m<1$, $0<k<b$, $0<i<a$, $t>A$, $0<b<a<191/500$. In particular $(3-\sqrt5)/2<191/500$.

The finite integer expansion in [split.py](split.py) gives respectively 954692, 1072036 and 1190766 positive terms and no negative terms. It follows that $\Phi>0$ in the interior, including at either orientation endpoint by the first and last coefficients. Thus $L-R$ is nonsingular there for **all** $t>A$ at fixed spectra and orientation. It is positive definite at large $t$ since $R\preceq I$ and $K\succeq0$, hence throughout by continuity. This last step avoids inferring positivity merely from a determinant at one point.

Weak parameter boundaries follow by continuity: interpolate $d=(1-r)d_0+rD_*$ with $0\le r\le1$ fixed as the spectral data approach the boundary through the interior. The orientation realizing it varies continuously by the trace formula, since $d_1>d_0$. Equivalently, use real rotations with squared sine $(d-d_0)/(d_1-d_0)$. This proves the claim.
