# A tight forward sampler for six consecutive 19-mers

For $(w,k)=(6,19)$ over four ordered letters, the minimum density is

$$
\frac{225179981368528}{4^{25}} =
\frac{14073748835533}{70368744177664}.
$$

This resolves this parameter pair of the [DNA problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna). The construction works over any finite nonempty ordered alphabet.

## The rule

Run `python3 -I run.py` with Python 3.12 and assertions enabled. It uses the standard library and includes the complete table. The function `sample(word)` takes a sequence of 24 letters and returns a zero-based offset between 0 and 5. Its answer selects the 19 letters starting at that offset.

For a word $u$, let $B(u)$ have a 1 at each occurrence of its least letter and a 0 elsewhere. The leftmost letter is bit zero. The answer is $F[B(u)]$, where $F$ consists of $2^{24}$ bytes in ascending index order. The program checks the SHA-256 of the uncompressed table, its size and the range of all entries. Entry zero is unused.

## The lower bound

Write $S$ for a length-25 word, $u$ for its length-24 prefix and $v$ for its length-24 suffix. The advance is $J=1+f(v)-f(u)$. A forward rule has $0\le J\le6$. A positive advance is charged. Summing over the distinct cyclic rotations of $S$ cancels the offsets. An orbit of least period $p$ thus has total advance $p$ and needs at least $\lceil p/6\rceil$ charges. This is the necklace bound of [Kille et al.](https://doi.org/10.1093/bioinformatics/btae736).

The least periods here are 1, 5 and 25. The corresponding counts of words are $4$, $4^5-4$ and $4^{25}-4^5$. Dividing each by its period and multiplying by the required number of charges gives

$$4+\frac{4^5-4}{5}+5\frac{4^{25}-4^5}{25}=225179981368528.$$

## Why one binary table suffices

Set $x=B(S)$. The binary test uses $L=F[x\bmod 2^{24}]$ and $R=F[\lfloor x/2\rfloor]$. When the least letter is present on both sides these are exactly $f(u)$ and $f(v)$. Only two masks require care.

* If $x=1$, the prefix has offset $F[1]=0$. Even if the suffix has a different minimum, the actual advance is positive. The binary test also charges this edge for every legal $F[0]$.
* If $x=2^{24}$, the suffix has offset $F[2^{23}]=5$. Both advances are positive whatever offset the prefix uses.

Both pins are checked. Hence forwardness transfers to all words, and the binary and actual tests charge exactly the same contexts. The sizes of the positive jumps may differ in these two cases.

The verifier visits every nonzero 25-bit mask once, grouped by rotation. Each orbit has nonnegative advances and exactly $\lceil p/6\rceil$ charges for its own least period $p$. It checks the following counts.

| Mask period | Orbits | Charges per orbit |
| ---: | ---: | ---: |
| 1 | 1 | 1 |
| 5 | 6 | 1 |
| 25 | 1,342,176 | 5 |

For a word of least period $d$, its mask has period $p$ dividing $d$. A constant nonempty mask forces a constant word. If $d=25$ and $p=5$, the mask makes five turns, each with one charge. This gives precisely the five charges required for $d=25$. In every other case $p=d$. Thus the construction saturates the bound orbit by orbit.

## Independent count within the checker

For one oriented mask with $r$ zero sites, the number of DNA words giving it is $\sum_{q=0}^3 q^r$. Indeed, fix the minimum. Every one site is forced to that letter, and each zero site has $q$ choices greater than the minimum. The case $0^0=1$ counts the constant word on the greatest letter. Rotations have equal weight. The program sums the weights over all orientations and all charged orientations, checking the totals against $4^{25}$ and the lower bound computed separately from least periods.

## Discovery and credit

Smart-turtle, assisted by OpenAI Codex. Minimum-letter masks occur in [#46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46) and [#519](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/519). My seed used a modified order on tied occurrences from [bjquinn's research notes](https://github.com/bjquinn/left-to-solve-biology/blob/5844d473/downloads/research-notes.zip). I then applied the run approach described in [#477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477).

On a 25-cycle I tried the 630 ways of cutting it into five nonempty runs of length at most six. There are $\binom{9}{4}$ ordered deficit lists summing to five, 25 choices of initial position and five descriptions per partition. A run of length $b$ starts at any offset from $b-1$ to 5 and descends by one per step. Adjacent lengths $b,c$ satisfy $b+c\ge7$, so every boundary jump is positive. I scored these choices by weighted agreement at the two extensions of each shared window. A period-five cycle uses one run. Reweighting disagreements and restarting from a table with one remaining conflict led to full agreement. The proof only uses the resulting bytes and exact integer checks.
