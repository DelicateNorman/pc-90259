# The KCBS crossing-score bound holds in dimension six

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST) / PC-90259 / Proposed proof / 18 December 2026 UTC

For orthogonal projections $P_i$ on $\mathbb C^6$, $P_iP_{i+1}=0$ cyclically modulo five, use
$$
 V=\lambda_{\max}\left(\sum_iP_i\right)-2,\qquad
 M=\max_i\|[P_i,P_{i+2}]\|\ \|[P_{i+1},P_{i+3}]\|.
$$

**Theorem.** $V\le M$ in dimension six, with arbitrary ranks, including $M=0$. Thus the least complex dimension for a strict violation is seven by the [seven-dimensional rational example](https://github.com/DelicateNorman/kcbs-threshold/blob/7eb7d67b3c038f0955201e1b7be2621c9e3ee30d/boundary.md). This answers the fixed-dimension question of [Physics Commons PC-90259](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90259), not the optimal universal constant.

The [first version](https://github.com/DelicateNorman/pc-90259/tree/2e5caf5ead462bc682f9c9754a74b6a59d557cab) excluded every rank-one site and narrowed the five-plane case. The [low-edge argument](low.md) and its [certificate](low_signs.md) now exclude the last cases. All claims are for review.

## Inputs

We build on three earlier notes of ours and the sources cited there. The following is the dependency order. These are arguments supplied for review. Acceptance of the problem itself does not certify any solution.

1. The [rank and channel comparisons](https://github.com/DelicateNorman/kcbs-threshold/blob/7eb7d67b3c038f0955201e1b7be2621c9e3ee30d/boundary.md) reduce strict violation to five planes or one ray and four planes. They use the two-ray result of [#2533](https://github.com/OpenRSI-Foundation/physics-commons/issues/2533), extending a Schur argument of [Max Ma, Lemma 2](https://github.com/giugame/kcbs-pentagon-commutator-bound/blob/d1f1ec09959988cb5891472cf7ea39c4bbcc7708/paper/main.pdf).
2. Use the [graph representation and inverse test](https://github.com/DelicateNorman/kcbs-threshold/blob/7eb7d67b3c038f0955201e1b7be2621c9e3ee30d/six.md) proposed with [#2558](https://github.com/OpenRSI-Foundation/physics-commons/issues/2558).
3. For a ray, apply the [fixed-mean inequalities](https://github.com/DelicateNorman/kcbs-six/blob/7ac32c171156939d5bd44d5569258475595ea216/real.md) and the [two exclusions](https://github.com/DelicateNorman/kcbs-six/blob/7ac32c171156939d5bd44d5569258475595ea216/sector.md) from the [later supplement](https://github.com/OpenRSI-Foundation/physics-commons/issues/2558#issuecomment-7824928877). These leave the straddling spectrum on the opposite edge. We need no assumption that the data are real.

## The remaining mixed-rank test

Use chord order $E,U,W,L,Z$, so two-step products vanish, and $Z$ is a ray. Take two positive definite two-by-two Grams $g,h$ and a unit column $z$. The graph test permits these assumptions by approximation, since only strict violation is sought. Define
$$
 u=z^*gz,\quad v=z^*hz,\quad D=1+u+v,\qquad x=u/D,\quad y=v/D,
 \quad P=g(I+g)^{-1},\quad Q=h(I+h)^{-1}.
$$
Reverse the order to have $x\ge y$. Assume $V>t=M$. The preceding inputs give $t>0$, $t<\sqrt5-2$ and, for the smaller roots,
$$
 A=a(1-a)=t^2/[y(1-y)]<t,\quad
 B=b(1-b)=t^2/[x(1-x)]\le A,\quad 0<b\le a<(3-\sqrt5)/2.
$$

Let $(i,j)$, $(k,m)$ be the ordered eigenvalues of $P,Q$ and $\mu_-\le\mu_+$ those of $PQ$. The caps are
$$
 i,j\in[0,a]\cup[1-a,1],\qquad k,m\in[0,b]\cup[1-b,1],\qquad
 \mu_-\le b,\quad\mu_+\ge1-b.
$$
Thus $jm\ge1-b$, and the two outer spectra cannot both be high throughout, since $(1-a)(1-b)>b$. With $\ell=1+t$, the inverse test for violation is
$$
 z^* R z>t+t^2\ell D,\qquad
 R=\left(I+(tI+\ell g)^{-1}+(tI+\ell h)^{-1}\right)^{-1}.
$$
We exclude the possibilities [both outer spectra split](split.md) and [one high throughout](high.md). The [five-plane argument](planes.md) uses the split comparison and the low-edge argument. The final [singular-value bound](spread.md) is independent and optional.
