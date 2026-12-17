# Exact forward sampling of three consecutive 19-mers

For the four-letter alphabet, [run.py](run.py) attains the necklace lower bound at $(w,k)=(3,19)$. It charges **6,397,158,561,610 of the 17,592,186,044,416 contexts**. The reduced density is $3198579280805/8796093022208$. Here $19=6\cdot3+1$. This resolves this pair in the [sampling problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna). It makes no claim about optimality at other parameters.

Run `python -I -B run.py` with assertions enabled. Only the standard library is used. Call `sample(window)` on a string of 21 letters ordered A < C < G < T. The result is a zero-based offset in $\{0,1,2\}$. All tests are on integers and the last line reports a point interval.

## Rule

Mark every position occupied by the least visible letter. Bit zero is the leftmost site. Read the 21 marks as a mask $u$. The two tables $F,G$ have respectively $2^{21}$ and $3072$ entries, one byte per entry, and are included as one compressed data block. Throughout, the same mark operation applied to a shorter list recomputes its own minimum.

* When $u=L=699050$, the ten odd sites are marked. Take the mask $t$ of the eleven even letters and return $G[1024+t]$.
* When $u=S=1398101$, the eleven even sites are marked. Take the mask $y$ of the ten odd letters and return $G[y]$.
* When $u=R=349525$, exactly the even sites from 0 through 18 are marked. Take the mask $y$ of the ten odd letters. Return 1 if either $G[1024+2y]$ or $G[1024+2y+1]$ equals 2. Otherwise return 0.
* In all remaining cases return $F[u]$.

The third case permits the rule on a nearly alternating window to respond to the neighboring alternating window. This matters because a strictly alternating mask could represent a word of period 22 as well as a word of period 2.

## Why the test covers all contexts

Take a 22-letter word around a circle. Offset $a$ followed by $b$ gives advance $1+b-a$. A negative advance is forbidden. A positive advance is charged. On one period of length $p$ the advances sum to $p$ and each is at most three. Thus there are at least $\lceil p/3\rceil$ charges. Rotation classes partition the contexts. This is the necklace bound of [Kille et al.](https://doi.org/10.1093/bioinformatics/btae736).

First mark the minima on the **whole** circle. These marks are nonempty. On deleting one site the remaining marks are exactly the window mask unless the sole minimum was deleted. The code allows an arbitrary offset at every such deletion.

### Ordinary masks

Omit the two strictly alternating masks for now. `ordinary()` checks one representative of every rotation class of the remaining nonempty masks. It checks every step including the cyclic wrap. There is one constant class, 186 classes of length 11 and 190,557 classes of length 22. The target for the list of offsets for a mask of period $p$ is $\lceil p/3\rceil$. Every variable output is tested at all three possible values, with one coupled case described below. In particular the argument does not require knowledge of the new minimum at a deletion.

The program checks that a variable window of a given mask occurs at most once in each such list. For a full mask of period 11 the two repetitions in a 22-letter word could in principle use different offsets. In fact these masks are doubled, so a single copy of the minimum cannot disappear. Also the special 21-site patterns have unequal entries eleven apart. The ordinary period-11 lists therefore use only fixed offsets, and their two copies cost $2\cdot4=8$. For the all-marked mask the original word is constant.

In the rotation class represented by $R$ the adjacent windows starting at sites 21 and 0 have masks $L$ and $R$. The eleven larger letters seen in $L$ consist of one letter followed by **exactly the ten odd letters of the R window**. If their mask $t$ is not 1, those ten have mask $y=t\mathbin{\mathrm{div}}2$. For $t=1$ the first letter is the unique minimum among the eleven and deleting it changes the minimum. Both possible R offsets are then allowed. The program checks all $1\le t<2048$ with these choices. Thus the coupling is checked without assuming the two windows share all letters.

For a fixed oriented mask with $r$ unmarked sites the number of original words is
$$\sum_{q=0}^3 q^r.$$
Indeed choose the common minimum, leaving $q$ possible larger letters at each unmarked site. Here $0^0=1$. This multiplicity is invariant under rotation. For every word the cyclic test gives the stated charge count. Summing across all words with a fixed mask and then rotating each word to the other masks in its orbit counts each oriented word exactly once. This justifies multiplying the per-orbit charge count by the multiplicity even when the individual step charges depend on the letters.

### Alternating masks

Start with a larger letter and list the eleven larger letters in order. Their own minimum mask is nonempty. Its two kinds of windows are a full list followed by a list without the first entry. Those windows have outputs $G[1024+t]$ and $G[t\mathbin{\mathrm{div}}2]$ respectively, with the second output unrestricted when $t=1$. Two slides rotate the list once. `alternating()` checks every such mask up to rotation with every unrestricted choice. The list-mask period is either 1 (all larger letters equal) or 11, so the resulting periods are 2 and 22 and the charge counts are 1 and 8.

For $r$ unmarked sites of this second mask, choose the secondary minimum with $q$ larger letters remaining. There are $3-q$ choices of the primary minimum below it. Thus the multiplicity for one orientation is $\sum_{q=0}^2(3-q)q^r$. The two phases are included in the list length. The same rotation count applies.

The program checks the combined mass against $4^{22}$ and computes the necklace bound independently by subtracting shorter periods from $4^p$ for each divisor $p$ of 22. The two parts of the count are

| Masks | Contexts | Charges |
| --- | ---: | ---: |
| Ordinary | 17,592,185,686,024 | 6,397,158,431,284 |
| Alternating | 358,392 | 130,326 |

The per-orbit proof also works over any finite nonempty ordered alphabet. The DNA count above is the submitted claim.

## Construction and credit

Smart-turtle, assisted by OpenAI Codex. The visible-minimum idea is used in [#46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46) and [#519](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/519). The second mask on alternating windows is related to [#841](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/841). The search used the return-order and peeling ideas in [bjquinn's research notes](https://github.com/bjquinn/left-to-solve-biology/blob/5844d473/downloads/research-notes.zip). I changed tie orders, repaired the permitted transitions by incremental SAT, and found a remaining conflict at the alternating boundary. Three primary entries and the R rule above resolve it with a compatible secondary table. The checker needs neither the search code nor a SAT solver.
