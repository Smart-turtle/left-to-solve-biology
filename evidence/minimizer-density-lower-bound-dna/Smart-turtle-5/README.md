# Exact density for four consecutive 17-mers on four letters

For $(w,k)=(4,17)$ I obtain
$$d_{\min}=\frac{1256584717464}{4^{21}}=\frac{157073089683}{549755813888}.$$
The construction below is a forward scheme, as in [Kille et al., Conjecture 1](https://doi.org/10.1093/bioinformatics/btae736). The result is for this parameter pair. No ordering of 17-mers is required.

## Lower bound

Write $f_i$ for the offset in the 20-letter window at circular position $i$ of a 21-letter word. Each step $1+f_{i+1}-f_i$ belongs to $[0,4]$ and contributes one charge precisely if positive. The steps over a least period $p$ sum to $p$. Thus each orbit must pay at least $\lceil p/4\rceil$, namely $1,1,2,6$ at $p=1,3,7,21$. The number of orbits of least period $p$ is $P_p/p$, where $P_p=4^p-\sum_{d\mid p,\,d<p}P_d$. The weighted sum gives the numerator above.

## The scheme

Run `python run.py` with assertions enabled. The only data are three offset tables. The program decodes the base64 string, decompresses it with bzip2 and checks the digest, sizes and ranges. In order, $F,L,R$ contain $2^{20},768,1152$ bytes. Each byte is an offset in $\{0,1,2,3\}$.

Use any fixed order on the four letters. Write $m(z)=\sum_{i:z_i=\min z}2^i$, **first site in bit zero**. For a 20-letter input $z$ let $u=m(z)$. Return $F[u]$ except at the 18 entries built by `exceptions`. A special entry gives a list of blocks, a table and a base index. In `sample` take the letters at the indicated sites of each block in order, compare these tuples lexicographically and compute the minimum mask $t$ of the resulting list. Return the byte at `base+t`.

Here are the indexing details. Write $H=2^{20}$, $A=(2^{21}-1)/7$. Take the two lists $(4,2,1)$ and $(6,3,5)$ with zero-based indices $j$. For each element $b$ form $a=(bA)\mathbin{\mathrm{xor}}H$. For roles $r=0,1,2$ let $s=0,-1,+1$ respectively. Rotate $a$ right by $s$ in 21 bits and keep the low 20 bits to obtain $u$. The center $s=0$ has the periodic pattern on its window. The other two roles are neighbors in a word with one flipped bit.

* In the first family read ordered pairs at $3i-j-s,3i+1-j-s$. Use $L$ with base $256r+(0,128,192)_j$.
* In the second family read single letters at $3i-j-s$. Use $R$ with base $128(3r+j)$.
* Read increasing $i$ from 1 to 6 inclusive with the following changes. Start at 0 when $j=0$ and $s\le 0$. End at 5 in the first family for $(j,s)=(0,-1)$. End at 7 in the second family for $j=2$, $s\ge 0$.

The program checks there are 18 distinct entries and each block uses only nonminimum sites within the window.

## Verification over all contexts

`verify` enumerates **all** $2^{21}-1$ nonempty masks $x$ of minimum letters on whole 21-letter contexts. One step moves bit zero to bit 20. It marks every rotation, obtaining 1, 2, 18 and 99858 orbits for the four possible periods. At rotation $i$ the low 20 bits give the window mask unless zero. In that case the unique minimum is outside, and the program tries all four offsets.

### Why the secondary checks cover every word

Whenever an exceptional window appears, `circle` translates its blocks back to actual circular positions by adding $i$ modulo 21. Identical tuples of positions are the same variable. The program checks that distinct blocks are disjoint, have the same size, and use only nonminimum letters. There are six or seven distinct blocks. The checker enumerates every nonempty set $T$ of them as possible global minima **among these blocks**.

For each list meeting $T$, the minimum mask in the list is determined by the intersection, in that list's order. For the lists missed by $T$, `settings` recurses on their union and tries every nonempty set of minima there. Each call fixes at least one further list. This includes every real word, by taking its actual minimum at each call. Extra orderings allowed by this test are harmless since every case must pass. This procedure checks overlap directly, without any independence assumption on neighboring windows. `charges` checks all forward inequalities, including the closing edge, and counts the positive steps.

### Ordinary masks

For mask period $p=1,7,21$ each turn must give $\lceil p/4\rceil$ charges, checked for every allowed list. Only masks of period 21 can see the special entries or lose the minimum. A period-seven mask repeated three times in a primitive word gives exactly six charges. A constant nonempty mask forces a constant word.

Each oriented mask of $r$ zeros has weight $W=\sum_{q=0}^3 q^r$, since the primary minimum leaves $q$ possible larger letters at each zero. Here $0^0=1$. A mask orbit contributes $pW$ contexts and $\lceil p/4\rceil W$ charges. Indeed rotating all lifts of a single representative once to each orientation is a bijection onto all contexts above that orbit.

### Masks of period three

Repeating a fixed one-charge schedule seven times would charge seven times even on a primitive context whose target is six. Instead each of the two mask orbits has seven blocks of size $b=2$ or $1$ covering all nonminimum sites. The checker works through 21 steps. For $|T|=7$ the blocks are identical, and the word has period three, so it must pay seven times in 21 steps. For every other $T$ the word has period 21 and must pay six times. The minimum mask already forces the word period to be divisible by three.

For a fixed orientation and a given $T$ the weight is
$$W_T=\sum_{q=1}^3\sum_{v=0}^{q^b-1}v^{7-|T|}.$$
After choosing the primary minimum, the block alphabet has size $q^b$. Its minimum in the word leaves $v$ larger symbols available. The sum of the weights times three gives the mass of the three orientations. For the charged mass, take all lifts of the representative, sum the checked charge counts over 21 steps and divide by seven. For each oriented word there are exactly seven step indices with its primary mask, and at each such index it arises from exactly one lift by inverse rotation. This remains true for words of period three.

| Primary mask | Contexts | Charged |
| --- | ---: | ---: |
| Ordinary | 4398032106094 | 1256580601744 |
| Period three | 14405010 | 4115720 |

The totals equal $4^{21}$ and the lower-bound numerator computed separately by least periods. All arithmetic is integral or rational.

## Discovery and credit

Smart-turtle, assisted by OpenAI Codex. I used the primary masks from [#46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46) and [#519](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/519), cyclic runs from [#477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477), the secondary idea from [#841](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/841), and a modified tie ordering from [bjquinn's research notes](https://github.com/bjquinn/left-to-solve-biology/blob/5844d473/downloads/research-notes.zip). My earlier [width-seven construction](https://github.com/Smart-turtle/left-to-solve-biology/tree/0b97f8fbd170606052f5c2348ea8efca7b5c1a84/evidence/minimizer-density-lower-bound-dna/Smart-turtle-4) used a neighboring window in the period-two case.

Here the two period-three families need different block alphabets and coordinated changes on both sides of a periodic window. I used SAT on the smaller overlapping schedules and optimized cyclic runs with penalties on conflicting extensions of a shared window. Only the final offset tables are needed for verification.
