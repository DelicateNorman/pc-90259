# Integer certificate for the low-edge inequality

Use the [preceding notation](low.md) and put $h=(\sqrt5-1)/2$, $\rho=h^2=1-h$ (here $h$ is a scalar constant). Choose coordinates
$$
 j=1/(1+x),\quad m=1/(1+y),\quad L=(1+x)(1+y),
 \quad u=rL,\quad v=im/r,\quad w=jk/r .
$$
All five variables lie in $[0,1]$, with $u>0$. Reflect the order if needed so that $x\le y$. Then $i=uvj$, $k=uwm$, and with $q_0=vw$ we have $r=u/L,\ s=rq_0$. The condition $r\le\rho$ is just $x\ge(c-y)/(1+y)$ for $c=(2+h)u-1$. The squared-score product is
$$
 T_0 T_2=AB/L^2,\quad
 A=\max(x,uv(1+x-uv)),\qquad B=\max(y,uw(1+y-uw)).
$$
For $A$ the first argument wins when $uv\le x$, since their difference is $(x-uv)(1-uv)$. Similarly for $B$.

## Ten regions

Let $x_*=(c-y)/(1+y)$. Use the following intervals. To avoid further constraints the table drops $x\le y$ after using it to obtain the lower bound on $y$.

|row|$u$|$y$|$x$|
|---|---|---|---|
|0|$[0,1]$|$[u,1]$|$[u,1]$|
|1|$[0,h]$|$[u,1]$|$[0,u]$|
|2|$[h,2\rho]$|$[c,1]$|$[0,u]$|
|3|$[h,2\rho]$|$[u,c]$|$[x_*,u]$|
|4|$[2\rho,1]$|$[u,1]$|$[x_*,u]$|
|5|$[0,\rho]$|$[0,u]$|$[0,u]$|
|6|$[\rho,h]$|$[c,u]$|$[0,u]$|
|7|$[\rho,h]$|$[u-\rho,c]$|$[x_*,u]$|
|8|$[h,1]$|$[u-\rho,h]$|$[x_*,u]$|
|9|$[h,1]$|$[h,u]$|$[x_*,u]$|

Indeed, $x\ge u$ is covered by row 0. For $x\le u$ decide whether $y$ is above or below $u$, then split at $y=c$ whenever internal. The threshold $c$ reaches $0,u,1$ at $u=\rho,h,2\rho$ respectively. In the last five rows, $y\ge\sqrt{u/\rho}-1\ge u-\rho$ if $u\ge\rho$, by $u\le\rho(1+y)^2$ and concavity between $\rho$ and 1. In particular $x_*\le u$ there since $(1+u)(1+u-\rho)-u/\rho=u^2-u+h>0$.

For a coordinate pair $(x,v)$ take choice 0 if the $x$ interval is $[u,1]$: $v$ then ranges over $[0,1]$ and $A=x$. Otherwise use both 1 and 2, splitting $v$ at $x/u$. Choice 1 takes $[0,x/u]$ and $A=x$; choice 2 takes $[x/u,1]$ and $A=uv(1+x-uv)$. Apply the same rule to $(y,w)$ and $B$. This gives $1+4\cdot2+5\cdot4=29$ checks.

## Target polynomial

Take $e=u$ on row 1 and $e=1$ elsewhere, and set $\theta=e(1-q_0)/3$. Thus $0\le\theta\le1$. Define
$$
 \begin{aligned}
 H_0&=L^2+u(L-u),\quad I_0=L^2-u(L-u),\quad G_0=2L(L-u),\\
 W_0&=(1-u)(1-uq_0)(1-v)(1-w),\\
 J_0&=(x-uv)(y-uw)(1+q_0)+w(x-uv)(1+uv)\\
    &\quad+v(y-uw)(1+uw)+2u q_0,\\
 D_0&=(1-q_0)(L+u)-(1+uv)(1+y)-(1+uw)(1+x)\\
    &\quad+v(1+uw)(1+y)+w(1+uv)(1+x)+W_0,\\
 K_0&=[4(L-u)-W_0]L^4-[(1+q_0)L-uq_0]H_0^2.
 \end{aligned}
$$
Then $1+b=H_0/L^2$, $g=rG_0/H_0$, $W=uW_0/L^2$, $J=uJ_0/L^2$, $(r-s)U_r=u^2 D_0/L^3$ and $(1+b)^2 C(g)=uK_0/L^6$.

Multiplying left minus right of (9) by $3L^{10}(1+b)^2/u$ gives the polynomial
$$
 \begin{aligned}
 &K_0\big[(3-e(1-q_0))AB L^2+e(1-q_0)u^2(L-u)^2\big]\\
 &\hspace{12mm}-3u L^3 I_0\big[(G_0-H_0)J_0+H_0D_0\big].
 \end{aligned}
$$

## Finite sign computation

For each interval $[a_0,a_1]$ map a new variable $z\ge0$ to $(a_0+a_1 z)/(1+z)$, using the new variable name also for the retired one. Substitute in order $v,w,x,y,u$. Clear each numerator and denominator of the substitution as in [the high case](high.md), using the current degree of the variable. Specifically the substitutions with varying endpoints $x/u$ use denominator $u(1+v)$, and $x_*$ uses $(1+y)(1+x)$. On rows 0, 4, 8 and 9 multiply also by $(1+v)(1+w)$ in the new variables.

Reduce powers of $h$ using $h^2=1-h$. For the resulting polynomial $A_0+hB_0$ with integer coefficient polynomials $A_0,B_0$, put $n=10^{85}$ and $j_0=\lfloor\sqrt{5n^2}\rfloor$. Check every coefficient of
$$
 2n A_0+(j_0-n)B_0,\qquad 2n A_0+(j_0+1-n)B_0
$$
is nonnegative. This brackets $2n(A_0+hB_0)$ coefficientwise in the sense of linear interpolation. The integer calculation in [low.py](low.py) verifies all 29 groups, with 5,256,036 positive terms in each of the two aggregate counts and no negative terms. See [the output](low_output.txt).

This proves (9) at every finite substitution. Right endpoints follow by continuity of the original expressions at $u>0$; take limits first in $v,w$, then $x$, then $y$, then $u$ as needed. The [independent matrix checks](frames.py) use no interval argument: they compare the polynomial before these substitutions against reconstructed six-dimensional systems. They serve only as controls.
