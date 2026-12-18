# One outer matrix high throughout

Use the notation of [the split case](split.md), except that $1-a\le i\le j$ while $k\le b$ and $jm\ge1-b$. The larger matrix in this section is $P$ in the sense that its entire spectrum is high. We prove that for every $\lambda\ge0$
$$
 L=tI+\ell B\frac{\lambda^2 g+J}{(1+\lambda)^2}\succeq R,\qquad J=I+h.
$$
In particular take $\lambda=(1-x)/x$. Then the expectation of the fraction on the line vector $z$ equals $D x(1-x)$, ruling out strict violation. If it is $Q$ that is high throughout, first interchange $P,Q$ and $x,y$, and replace $b$ by $a$. Indeed $1-b\ge1-a$, the other outer spectrum has its low value at most $a$, and then the required scalar is $A D y(1-y)=t^2 D$. The proof of this section does not require an ordering of $x,y$.

## Removing a square

Keep $X,Y,p,q,T,d,d_0,d_1,H,C$ as in the split case; put $u'=1-X+p$ and $v'=1-Y+q$ (the determinants of $I-P,I-Q$). Both are positive. Then
$$
 u'g=P-pI,\qquad v'J=Q+(1-Y)I,\qquad
 u'v'\det(g+J)=d.
$$
For the last identity multiply $g+J$ on the left by $I-P$ and on the right by $I-Q$. Thus $u'v'\operatorname{tr}((\operatorname{adj}g)J)=d-u'-pv'$.

Set $N=B(\lambda^2 g+J)$ and $r=(1+\lambda)^2$. Expand
$$
 \begin{aligned}
 F(\lambda)&=u'v' H r^2 \det(L-R)\\
 &=u'v'\{H[t^2r^2+t\ell r\operatorname{tr}N+\ell^2\det N]
   -t r^2\operatorname{tr} C-\ell r\operatorname{tr}(CN)+d_p d_q r^2\}.
 \end{aligned}
$$
For example $u'v'\det N=B^2[pv'\lambda^4+(d-u'-pv')\lambda^2+u']$. Now form
$$
 \mathcal Q(\lambda)=
 \frac{d F(\lambda)-\ell^2 B^2 H[pv'\lambda^2-(d-u'-pv')\lambda+u']^2}{(1+\lambda)^2}.
$$
This is a polynomial of degree at most two. Indeed modulo $(1+\lambda)^2$ only $u'v'\ell^2 H\det N$ survives in $F$; after the square subtraction both value and derivative at $-1$ vanish, by the displayed formula for $\det N$.

Write $\mathcal Q=q_0+2q_1\lambda+q_2\lambda^2$ and use the two normalized polynomials
$$
 E_0=\frac{q_0}{u'\ell^2},\qquad
 E_1=\frac{q_0q_2-q_1^2}{u'v'd\ell^4 B}.
$$
The exact divisions are checked by [high.py](high.py). Positivity of both on the interior gives $\mathcal Q>0$ for all real $\lambda$. Hence $\det(L-R)>0$ for all finite $\lambda\ge0$. As in the split proof we use this for all $t>A$ and start at large $t$ to conclude positive definiteness.

## Ranges for the sign checks

The larger outer eigenvalue $m$ of $Q$ obeys $1-b\le m<1$. Put $n=(1-b)/m$ so $n\le j$. As in the split proof set $G=b(1-b-pq)$, $D_*=G/(1-b)$. The determinant parameter satisfies $d_0\le d\le\min(d_1,D_*)$. In the opposite alignment giving $d_1$ the products are $im$ and $jk$, with $jk\le b$. Thus the upper bound is $D_*$ when $i\le n$, and $d_1$ when $i\ge n$. We have two ranges:

| region | lower and upper limits for $i$ | limits for $d$ |
|:---|:---|:---|
| 0 | $[1-a,n]$ | $[d_0,D_*]$ |
| 1 | $[n,j]$ | $[d_0,d_1]$ |

## Certificate

Use positive new variables on the right in the following ordered substitutions, clearing each denominator to the degree in the variable then being replaced. First substitute
$$
 d \gets \frac{d_0+dG}{1+d(1-b)}\quad\text{in region 0},\qquad
 d\gets\frac{d_0+d d_1}{1+d}\quad\text{in region 1}.
$$
Process each coefficient in the new $d$ separately. Substitute
$$
 i\gets\frac{(1-a)m+i(1-b)}{m(1+i)}
 \quad\text{or}\quad
 i\gets\frac{1-b+i j m}{m(1+i)}
$$
in region 0 or 1 respectively. Then
$$
 j\gets\frac{1-b+j m}{m(1+j)},\qquad
 m\gets\frac{1-b+m}{1+m},\qquad
 k\gets\frac{b k}{1+k}.
$$
Finally set $t\gets a(1-a)+t$, process each new $t$ coefficient separately, and set $b\gets ab/(1+b)$ and $a\gets191a/[500(1+a)]$. These parametrizations cover the indicated interiors, as can be seen by reversing the order. The degree in $d$ is two for $E_0$ and three for $E_1$; the degree in $t$ is at most four and eight respectively. Thus there are six groups to check for $E_0$ and eight for $E_1$, each with at most five or nine $t$ coefficients.

The checks use integer arithmetic. The implementation extracts coefficients by successive derivatives, dividing the $r$th differentiated polynomial cumulatively by $r!$. This works also for the homogeneous substitutions: a coefficient $c_s$ in degree $n$ contributes $c_s Y^s Z^{n-s}$ when replacing the variable by $Y/Z$. No inference is made from finitely many floating-point samples.

The [integer expansion](high.py) gives only nonnegative coefficients and nonzero polynomials for every group. Here all factors divided out in $E_0,E_1$ are positive. With positive substitution variables and $t>A$, both polynomials are strictly positive by the constant power of the new $t$. Hence the matrix inequality holds in the interior. For finite Grams, limits give the semidefinite inequality also at the boundaries. In detail the parameter boxes have continuous endpoints: take fixed interpolation fractions in the two intervals of the table and approximate them and all the spectral parameters by interior values. The rotation can be chosen by its squared sine $(d-d_0)/(d_1-d_0)$. When $d_1=d_0$, $P$ or $Q$ is scalar and the relative basis is immaterial. This proves the one-high comparison.

Together the two comparisons exhaust the mixed case, since $\mu_+\ge1-b$ forces each outer matrix to have a high eigenvalue and $\mu_-\le b$ prevents both from having two. The argument compares matrices on the whole two-space, but the scalar evaluation of the last fraction at $\lambda=(1-x)/x$ is made for the ray. In particular the latter step does not give the same conclusion for five planes.
