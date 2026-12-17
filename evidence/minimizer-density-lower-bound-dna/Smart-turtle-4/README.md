# Exact density for seven consecutive 15-mers on a four-letter alphabet

For $(w,k)=(7,15)$ I get exactly
$$3198579280810/4^{22}=1599289640405/8796093022208.$$
This settles this parameter pair of [Kille et al., Conjecture 1](https://doi.org/10.1093/bioinformatics/btae736). My rule is a forward scheme. It does not require a total order on 15-mers.

## Lower bound

Let $f_i$ be the offset in the length-21 window starting at position $i$ in a circular word of length 22. Each step $1+f_{i+1}-f_i$ has to be nonnegative, is at most 7, and contributes one charge precisely when positive. Over a least period $p$ the sum of the steps is $p$, so at least $\lceil p/7\rceil$ rotations must be charged. There are $P_p/p$ such orbits, where $P_p=4^p-\sum_{j\mid p,\ j<p}P_j$. For $p=1,2,11,22$ the required charge counts per orbit are $1,1,2,4$. Summing gives the numerator above.

## Rule

Run `python run.py` with assertions enabled. `sample` takes a sequence of 21 letters, with any fixed ordering of the alphabet. Put $m(z)=\sum_{i:z_i=\min z}2^i$. Thus bit **zero** represents the first letter. Write $A=(2^{22}-1)/3$, $B=2A$, $S=A$, $L=B\bmod 2^{21}$ and $R=A-1$. For a window $z$ let $u=m(z)$. Use the following offsets, with zero-based sites.

* $u=L$: let $t$ mark the minima in the eleven even sites. Use $G[1024+t]$.
* $u=S$: let $h$ mark the minima in the ten odd sites. Use $G[h]$.
* $u=R$: let $h$ mark the minima in the ten odd sites, ignoring the extra nonminimum at site zero. Use $(G[1024+h]+1)\bmod 7$.
* Otherwise use $F[u]$.

`DATA` holds bzip2-compressed, base64-encoded bytes, one offset per entry. The first $2^{21}$ bytes give $F$ and the remaining 3072 give $G$. The checker verifies the digest, sizes and range. No search or numerical optimization is needed to verify the witness.

## Exhaustion by equivalence classes

The checker groups all $4^{22}$ contexts exactly. Both the mass and the charged count are integer sums. Let $x=m(z)$ now denote the minimum mask on a **whole** 22-letter context. In the first window its restriction is $u=x\bmod 2^{21}$. When that restriction vanishes, the window has lost a unique minimum, so its true offset is allowed to take *any* value from 0 to 6. Rotating one site moves bit zero to bit 21. The program checks every step including the closing edge.

### Ordinary masks

Excluding $A,B$ leaves 1, 186 and 190557 mask orbits of lengths 1, 11 and 22. The program marks every rotation and checks the total number of distinct nonzero masks covered. On each orbit, all ordinary offsets are fixed by $F$. Slots with restriction $0,S,L,R$ are tried over the Cartesian product of all seven values per slot, except for the adjacent pair below. The program checks that each exceptional type appears at most once. Thus every realization gives the same number $\lceil p/7\rceil$ of charges for one turn of the mask of period $p$. A repeated length-11 mask in a primitive length-22 word gives twice two charges. A constant nonempty mask forces a constant word.

The coupled case is an $R$ window immediately followed by an $L$ window. The ten odd sites of the first are the first ten even sites of the second. Given the eleven-bit secondary mask $t$ of the second, the first sees $h=t\bmod 1024$ unless $t=1024$, in which case all seven first offsets are tested. This is a necessary condition on the pair, so the test covers every real pair. The table satisfies $G[1024+h]=G[2048+h]$ for $1\le h<1024$, and $G[2048]=6$. Unless $t=1024$, the first offset thus equals the second plus one modulo seven. The surrounding offsets are 0 and 5. In $0,a,b,5$ the three edges always have exactly two charges, even for $b=6$ and arbitrary $a$.

A mask with $r$ zeros has $\sum_{q=0}^3 q^r$ realizations, choosing the common minimum and then one of the $q$ greater letters at each zero. This includes $0^0=1$. For each orbit the program multiplies this weight by the period for mass and by the verified charge count for the charged mass. Equivalently, take each word above one representative mask and sum its successive rotations for one mask period. Each oriented word above each mask occurs exactly once since rotation is a bijection.

### Alternating masks

Start with $B$. Its minimum occupies the odd sites. Let $t$ mark the minimum among the eleven remaining letters. The first two offsets are $G[1024+t]$ and $G[t\mathbin{\gg}1]$ unless $t=1$, when the latter is unrestricted. Each pair of steps rotates $t$ once. For each of the 2047 possible nonzero secondary masks, grouped in cyclic orbits of length $d=1$ or 11, the program checks the $2d$ offsets, including every choice at the possible single unrestricted slot. This covers both primary orientations. If $d=1$ all eleven remaining letters coincide. Otherwise the period is 22.

For $r$ zeros in $t$, its weight for a fixed orientation is $\sum_{q=0}^2(3-q)q^r$. The secondary minimum has $q$ greater letters and the primary minimum can be chosen in $3-q$ ways. The same rotation bijection applies.

| Class | Contexts | Charged |
| --- | ---: | ---: |
| Ordinary | 17592185686024 | 3198579215644 |
| Alternating | 358392 | 65166 |

The masses sum to $4^{22}$ and the charge total equals the independently computed lower bound. No rounding is used.

## Discovery and credit

Smart-turtle, assisted by OpenAI Codex. I used the minimum masks of [#46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46) and [#519](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/519), the run decomposition of [#477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477), the secondary-mask idea in [#841](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/841), and a modified ordering of ties based on [bjquinn's research notes](https://github.com/bjquinn/left-to-solve-biology/blob/5844d473/downloads/research-notes.zip). My earlier [width-three construction](https://github.com/Smart-turtle/left-to-solve-biology/tree/eef7850625a9cb6a8c07aec95e4ee07b97d2d5af/evidence/minimizer-density-lower-bound-dna/Smart-turtle-2) used the exceptional window on the other side.

At width seven, trying to make every exceptional slot independent caused conflicts between the optimal runs. I moved the extra exceptional slot to the predecessor of $L$. This lets it infer the next offset up to a single hidden minimum. I used a SAT search for the small table and iterated minimum-cost cyclic run assignments with penalties on disagreements for the large table. The certificate checks the final tables independently of these heuristics.
