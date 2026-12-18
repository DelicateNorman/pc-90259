# A further restriction on the two-channel edges

Here is an independent comparison that works in arbitrary finite dimension. Use chord order $L,U,W,R,Z$ for projections. On the middle edge let $c$ and $b$ be the smallest and largest **positive singular values** of $U$ restricted to the range of $W$. Assume $b<1$. We claim
$$
 V\le\max\{M,\ b^2/(1+b),\ b-c\}.
$$
If there are no positive singular values, the five-site Gram minus the identity is supported on a path and $V\le0$ by alternating signs. For one positive singular value the spread term vanishes. In six dimensions, any common direction on an edge gives a reducing line and leaves the known five-dimensional case, so $b<1$ is sufficient for the search.

## A single multiplier for every channel

Take $t>0$ at least as large as the displayed maximum and put $\ell=1+t$. Repeat the [comparison of Schur complements](https://github.com/DelicateNorman/pc-90247/blob/50f995fa4f04a9ac368a0e24568148f836ac48f0/channel.md) using this trial $t$ in place of $V$, without assuming the middle overlap has rank one. On the direct sum of the endpoint ranges the lower Gram complement is nonnegative. Thus to prove that the Gram is bounded above by $(2+t)I$ it suffices to show
$$
 (\ell^2-1)I+X[(I+J)^{-1}-\ell(\ell I-J)^{-1}]X^*\succeq0,
$$
where $X=\operatorname{diag}(L|_{\operatorname{ran} U},R|_{\operatorname{ran} W})$ and $J$ has zero diagonal blocks and the middle overlap and its adjoint off-diagonal. The eliminated pivots are positive by $b<1$.

For a singular value $s>0$ let $D_s=(1-s^2)(\ell^2-s^2)$. In its singular-vector coordinates the bracket divided by $\ell+1$ has diagonal entries $ts^2/D_s$ and off-diagonal entries $-s(\ell-s^2)/D_s$ by direct inversion. Zero channels contribute zero. We may add $\rho J$ to this scaled bracket to make it positive semidefinite provided
$$
 \frac{1}{(1+s)(\ell-s)}\le\rho\le\frac{1}{(1-s)(\ell+s)}
$$
for every $s$. Indeed these are $(\ell-s^2\mp ts)/D_s$. The denominator $(1-s)(\ell+s)=\ell-ts-s^2$ decreases, so the smallest upper endpoint occurs at $c$. The lower endpoints have maximum at $c$ or $b$ by concavity of $\ell+ts-s^2$. The lower endpoint at $b$ is at most the upper one at $c$ precisely when $t\ge b-c$. All lower endpoints are at most one because $t\ge b^2/(1+b)$.

Choose $\rho$ as the largest lower endpoint. The remaining part of the scaled difference is $tI-\rho X J X^*$, which is nonnegative since
$$
 \|X J X^*\|=\|LUWR\|=\|[L,U][W,R]\|\le M.
$$
The product identity uses the two-step zeros. This proves the bound. In particular any remaining violation requires on **every** edge either $b^2/(1+b)>M$ or $b-c>M$.
