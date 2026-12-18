# Applying the parallel sums to five rank-two sites

Use chord order $E,U,W,L,Z$ with edges $0,1,2,3,4$ starting at $EU$. Write $T_i$ for the **squared** edge scores, so $M^2=\max_i T_iT_{i+2}$. Call an edge split if its two squared principal cosines lie on different sides of $1/2$.

**Claim.** A violation with all edges split is impossible. More generally, for transverse graph data, label the edges so that $T_4$ is largest and $T_3\ge T_0$. It suffices that edges 0, 1 and 2 all be split.

To see this, work with positive definite finite Grams in the [graph test](https://github.com/DelicateNorman/kcbs-threshold/blob/7eb7d67b3c038f0955201e1b7be2621c9e3ee30d/six.md). In this paragraph $\mathcal D=I+g+h$ is a matrix. The compression for edge 4 is $\mathcal D^{-1/2}g\mathcal D^{-1/2}$. Its product with its complement is $\mathcal D^{-1/2}K_p\mathcal D^{-1/2}$, since
$$
 K_p=g-g\mathcal D^{-1}g.
$$
Indeed multiplication by $g^{-1}+(I+h)^{-1}$ gives the identity. Thus $K_p\preceq T_4\mathcal D$ and $K_q\preceq T_3\mathcal D$.

Write $t=M$ and suppose $V>t$, hence $t<\sqrt5-2$. Since $T_4\ge t$, the two crossing scores $T_1,T_2$ are at most $t$. Also $T_0^2\le T_0 T_3\le t^2$. Put $A=\max(T_0,T_1,T_2)$ and $B=\max(T_1,T_2)$ and take $a,b\le1/2$ with $a(1-a)=A$, $b(1-b)=B$. The split hypotheses give exactly $i\le a$, $k\le b$ and $\mu_+\ge1-b$ in the [parallel-sum comparison](split.md). It holds also at $t=A$ by continuity. Consequently
$$
 R\preceq tI+\ell B(K_p+K_q)/2
 \preceq tI+\ell B T_4\mathcal D
 \preceq tI+\ell t^2\mathcal D.
$$
This contradicts the graph test. The all-split conclusion needs no assumption about a tie for largest score; the displayed labeling always exists by rotation and reflection. A nontransverse strict violation with all edges split would persist under graph approximation, since straddling is open.

## What a counterexample would still require

Assume the mixed-rank exclusion. Two incident nonsplit edges (each with both squared cosines on the same side of $1/2$, allowing equality) are impossible in a violation. Let $\xi$ be a top eigenvector of the sum and compress the common plane to the line through the projection of $\xi$ onto it. If this projection vanishes, any line in the plane works. The Rayleigh quotient is unchanged, and no crossing score increases: on each incident edge the new squared cosine is a convex combination of the old two, and $s(1-s)$ is monotone on their interval. The other edges are unaffected. This gives a mixed-rank violation, a contradiction.

If both cosines squared on an edge were at least $1/2$, both incident overlap forms on the neighboring edges would be at most $I/2$ at their common sites, by two-step orthogonality. This would give adjacent nonsplit edges. Consequently **one or two isolated nonsplit edges are necessary, and both squared cosines there are at most $1/2$**. The preceding argument puts at least one such edge among 0, 1 and 2 in the indicated labeling for transverse data. No claim of sufficiency is intended.

## Finishing the proof

To exclude strict violation, it suffices to work with transverse planes with both principal cosines strictly between zero and one on every edge. Indeed this is dense by the graph approximation, choosing invertible graph maps; common directions were already excluded. If the orientation invariant $\Delta$ in the [sextic theorem](https://github.com/DelicateNorman/kcbs-six/blob/7ac32c171156939d5bd44d5569258475595ea216/invariants.md) vanishes, the system is a direct sum of qutrits. The bound holds on such sums because each summand's scores are bounded by the corresponding full scores.

Suppose $V>t=M$. Call an edge **low** if both its squared principal cosines are at most $1/2$. By the preceding restrictions there are one or two low edges, isolated; all the other edges split. In the labeling with $T_4$ largest and $T_3\ge T_0$, at least one low edge is among 0, 1, 2. But we proved $T_0,T_1,T_2\le t$ in this labeling. Now rotate the system so that such a low edge is edge 1, without keeping the previous labels. Its two neighbors split. This is exactly the situation of the [low-edge inequality](low.md), which gives $V\le t$, a contradiction. This exhausts the ranks and proves the theorem.
