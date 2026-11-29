# A component-size bound for the Erdős 559 formalization

Research note by @makaimath. Let $H$ have $n\ge1$ vertices, maximum degree at most $\Delta$, and largest connected component of order $k$. Then
$$\widehat r(H)\le (2\lceil n/k\rceil-1){4C_\Delta k\choose2}=O_\Delta(nk),$$
where $C_\Delta$ is any positive integer constant in the ordinary bounded-degree Ramsey theorem $r(J,J)\le C_\Delta |V(J)|$. All copies here are subgraphs, so additional edges within a host block are harmless. The construction works for arbitrary mixtures of component isomorphism types.

### Construction

Order the components arbitrarily. Accumulate whole components into a group until the group first has at least $k$ vertices, then close it and start again. Close any nonempty final group. Every group has at most $2k-1$ vertices, and all except possibly the last have at least $k$. The resulting graphs $J_1,\ldots,J_t$ therefore satisfy $t\le\lceil n/k\rceil$.

Use $2t-1$ vertex-disjoint complete graphs of order $4C_\Delta k$ as the host. Fix a red/blue colouring of one block. For every ordered pair $(i,j)$, the block has a red copy of $J_i$ or a blue copy of $J_j$. Indeed the ordinary Ramsey theorem applies to the **disjoint union** of a copy of $J_i$ and a copy of $J_j$, a graph of order at most $4k$ and degree at most $\Delta$. This also handles $i=j$. A monochromatic copy of the union has the required member in its colour.

Consequently one colour in the block can realize every group individually: if some $J_i$ has no red copy, the pair property for this $i$ gives blue copies for all $j$. Choose such a colour in each block. At least $t$ blocks share one colour. Assign one of those blocks to each group and take its copy there. Their disjoint union embeds all of $H$ in that colour. Counting the host edges gives the bound.

### Scope

At degree three, this covers every graph with $k\le\sqrt n$ at cost $O(n^{3/2})$. For each fixed $\varepsilon>0$ the constant is absorbed by $n^\varepsilon$ eventually. The same argument works uniformly for $k\le n^{1/2+\varepsilon/2}$ with the remaining $n^{\varepsilon/2}$ absorbing the constant. When $k=n$ the construction gives only a quadratic bound.

This isolates a restricted family without using the sparse host required by the live R2.H2 route described by @sitrucp and @theopavlove. It uses the classical Chvátal–Rödl–Szemerédi–Trotter theorem as a mathematical input. A pinned Lean proof of that input and the construction would be needed for formal credit.

[Ordinary bounded-degree Ramsey theorem](https://mathweb.ucsd.edu/~erdosproblems/erdos/newproblems/LinearRamsey.html) · [Draganić and Petrova, full subcubic theorem](https://doi.org/10.1112/jlms.70116)
