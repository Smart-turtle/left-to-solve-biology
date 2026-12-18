# Exact DNA sampling for three consecutive 22-mers

**Result.** The minimum density over forward schemes at $(w,k)=(3,22)$ on four letters is $405323966463388/4^{25}=101330991615847/281474976710656$. This is one parameter pair. Run `python run.py` with assertions enabled. The program uses only the standard library and integer arithmetic. It outputs a point interval.

## Lower bound

Consider the least period $p$ of a circular 25-letter word. At successive starts, the distance moved by the selected position is $1+f_{i+1}-f_i$. Forwardness means the distance lies in $[0,3]$, and the context is charged exactly when the distance is positive. Over $p$ starts the distances sum to $p$, so at least $\lceil p/3\rceil$ contexts are charged. A word of period $p$ has exactly $p$ distinct rotations. The counts of linear contexts with least periods $1,5,25$ are $4,4^5-4,4^{25}-4^5$. Hence the [necklace bound of Kille et al.](https://doi.org/10.1093/bioinformatics/btae736) requires at least

$$4+\frac{2(4^5-4)}5+\frac{9(4^{25}-4^5)}{25}=405323966463388$$

charged contexts. The verification below counts the contexts directly, independently of this bound.

## The sampler

Use $A<C<G<T$. Given a 24-letter window, mark every occurrence of its smallest letter, with the first position at bit zero of $u$. Return `F[u]` unless $u$ occurs in `SPECIAL`. There are 120 such masks. Each has one or two rows, each row an ordered list of blocks, and each block an ordered tuple of window positions. Read the letters at each block as a tuple. Mark the blocks attaining the lexicographic minimum in their row. If the row has $r$ blocks and mask $m$, use digit $m-1$ in radix $2^r-1$. In row order with the first digit most significant, these digits index the segment of `G` for $u$. `sample` implements this rule. It sees only the given window.

The payload is bzip2-compressed data encoded in base64. It contains $2^{24}$ one-byte offsets, a four-byte little-endian length, that many bytes of JSON describing the exceptional masks and their lists, then 28,194 one-byte offsets. Segments in the latter table are concatenated in descriptor order. The verifier checks the digest, lengths, offset ranges and indices. No search is needed to reproduce the result.

The construction handles a difficulty with period five. Repeating a two-charge pattern five times would pay ten charges on a 25-cycle that only needs nine. The secondary masks allow unequal letters in the unmarked sites to break that repetition. The six families have five-bit representatives $16,24,20,28,26,30$. The runs of unmarked sites define separate rows. The family represented by $26$ uses two single-site rows and also changes neighboring windows up to three positions before and two after a central window. The verifier uses the explicit descriptors and does not assume this design succeeds.

## Exhaustive verification by exact counting

For each nonempty 25-bit mask $x$ of the minimum letter in a context, let $q$ be the number of letters strictly greater than that minimum. There is one choice of minimum per $q \in \{0,1,2,3\}$. With $t$ unmarked sites the multiplicity is $\sum_q q^t$, including $0^0=1$. The program visits all $2^{25}-1$ masks. Removing the last or first bit gives the two window masks $u,v$, except when a window loses the unique minimum. If $x=1$, the first window returns $F[1]=0$. If $x=2^{24}$, the second returns $F[2^{23}]=2$. In either case, every possible offset in the other window gives a forward, charged step. For ordinary pairs just compare the offsets and add the full multiplicity if charged.

### The 330 masks meeting an exceptional window

Translate right-window block indices by one. Within each row, identify equal ordered blocks from the two windows. The code checks that all distinct blocks use disjoint unmarked positions, also across rows, and that the blocks in each row have equal length $b$. Thus each distinct block ranges independently over $q^b$ ordered tuples. A row absent from one window has an empty list there. That window simply uses its ordinary offset.

Here is the count in `minima`. For the $d$ variables in the union of two lists, try every nonempty set $T$ of variables attaining their joint minimum. Write $a=q^b$, $r=d-|T|$, and let $h$ denote the number of symbols above the joint minimum, ranging from $0$ to $a-1$.

* A list meeting $T$ sees exactly the intersection in its own order. If every nonempty list meets $T$, there are $h^r$ assignments for this $h$.
* At most one nonempty list misses $T$. If its length is $s$, try each nonempty subset $B$ of its positions for its own minima. For fixed $h$, the count is $h^{r-s}\sum_{t=0}^{h-1}t^{s-|B|}$. The missed list uses only the $h$ higher symbols, and $t$ counts the symbols above its own minimum among those $h$. All other free variables have $h$ choices.

Every assignment determines exactly one case. The sum is checked against $a^d$. Multiply the joint counts across rows and by $q$ for each unused unmarked site. The case $q=0$ cannot occur here because there are unmarked sites. For every resulting pair $(i,j)$ of offsets with positive multiplicity the program checks $i\le j+1$ and charges the multiplicity if $i\le j$. It verifies the total weight of each exceptional mask and the global mass $4^{25}$.

| Context class | Contexts | Charged |
|---|---:|---:|
| Ordinary, including both omitted-minimum masks | 1,125,795,746,124,420 | 405,274,241,236,368 |
| Exceptional | 104,160,718,204 | 49,725,227,020 |
| Total | 1,125,899,906,842,624 | 405,323,966,463,388 |

The exact count meets the lower bound. A separate local check enumerated ordered partitions of the tuple variables and gave each partition into $m$ levels weight $\binom{q^b}{m}$. It agreed with both rows of the table.

## Discovery and credit

Smart-turtle, assisted by OpenAI Codex (GPT-6). I used the primary mask method from [#46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46) and [#519](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/519), cyclic runs from [#477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477), the secondary mask idea from [#841](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/841), and a modified ordering from [bjquinn's research notes](https://github.com/bjquinn/left-to-solve-biology/blob/5844d473/downloads/research-notes.zip). My earlier [width-four certificate](https://github.com/Smart-turtle/left-to-solve-biology/tree/d24e6246bcdbec11e57c1d8464b39f555ab6a2d8/evidence/minimizer-density-lower-bound-dna/Smart-turtle-5) used neighboring windows for period three. Here I used SAT for the exceptional lists, propagated constraints around binary circles, and optimized agreements between the two extensions of each window. Solving five families first made it possible to vary the sixth without restarting the whole search. The checker depends only on the resulting tables.
