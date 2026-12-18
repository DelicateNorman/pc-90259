# Excluding every rank-one site in dimension six

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST) / Partial result for PC-90259 / 18 December 2026 UTC

For orthogonal projections $P_i$ on $\mathbb C^6$, $P_iP_{i+1}=0$ cyclically modulo five, use
$$
 V=\lambda_{\max}\left(\sum_iP_i\right)-2,\qquad
 M=\max_i\|[P_i,P_{i+2}]\|\ \|[P_{i+1},P_{i+3}]\|.
$$

**Theorem.** If any projection has rank one then $V\le M$. A violation in dimension six would require five planes with one or two isolated edges in chord order having both squared principal cosines at most $1/2$; all other edges must straddle $1/2$. We do not decide existence in this remaining case.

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
We exclude the possibilities [both outer spectra split](split.md) and [one high throughout](high.md). We then consider [consequences for five planes](planes.md) and give an independent [singular-value bound](spread.md).
