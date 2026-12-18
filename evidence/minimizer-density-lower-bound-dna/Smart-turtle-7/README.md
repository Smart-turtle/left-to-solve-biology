# Exact forward sampling for four consecutive 25-mers on DNA

**Result.** For $(w,k)=(4,25)$ over four letters the minimum density is
$79511827903920484/4^{29}=19877956975980121/72057594037927936$.
This establishes one parameter pair. Run `python run.py` with Python 3.12, NumPy and assertions enabled. The output is a point interval.

## The lower bound and a binary certificate

Use the circular argument of [Kille et al.](https://doi.org/10.1093/bioinformatics/btae736). A window chooses an offset in $\{0,1,2,3\}$. A forward step from offset $a$ to $b$ satisfies $a\le b+1$, with a charge if $a\le b$. On an uncharged step the offset drops by exactly one. Four consecutive uncharged steps are impossible. Thus in a rotation orbit of length $p$ there are at least $\lceil p/4\rceil$ charges, by counting the $p$ cyclic intervals of length four with multiplicities. The prime $29$ gives four constant orbits of length one and $(4^{29}-4)/29$ orbits of length 29. This proves the lower bound $4+8(4^{29}-4)/29$ on the number of charged contexts.

Order the alphabet $A<C<G<T$. In each 28-letter window mark every position whose letter equals the window minimum. Number bits from the low end, so that the first position contributes $2^0$. For mask $u$ choose offset $F[u]$. The array in `run.py` stores four offsets per byte, $F[4j+i]$ in bits $2i,2i+1$ of byte $j$ starting at bit zero. `unpack` decodes the Base85/XZ payload and checks the SHA-256 digest. The dummy entry at index zero is never queried by the scheme.

## Why the finite check covers DNA

For a 29-letter context let $x$ be the mask of its minimum and set $H=2^{28}$. Normally the two windows have masks $u=x\bmod H$ and $v=\lfloor x/2\rfloor$. There are two exceptions.

* If $x=1$, the first offset is $F[1]=0$. Any possible offset in the second window gives a forward, charged step.
* If $x=H$, the second offset is $F[H/2]=3$. Any first offset gives a forward, charged step.

Thus in both cases using the dummy entry in the missing window gives the correct charge and forwardness. The program checks the two pins. The mask $x=0$ represents no context and is omitted from the DNA count.

The verifier takes all $2^{29}$ binary masks in blocks. Each successive pair of first-window indices $2j,2j+1$ in a block shares one second-window index. The code compares both first offsets to this same second offset. Values lie in $[0,3]$, so adding one in unsigned bytes is exact. For each number $r$ of marked positions, `histogram` counts the charged masks of weight $r$, using the low 20 bits and the fixed high bits in each block. All additions to the final sums use Python integers.

For $1\le r\le29$, one such mask represents
$\sum_{q=0}^{3}q^{29-r}$ DNA contexts. For each possible minimum there are $q$ strictly larger letters to use freely at the unmarked positions. We count $0^0=1$. The resulting number of charged DNA contexts equals the lower bound above.

As a second justification, the binary charge count including the dummy loop is $2+8(2^{29}-2)/29$. Thus every nonconstant binary orbit has exactly eight charges. Every nonconstant DNA context also has a nonconstant mask. Both orbits have length 29, and projection of the context onto its minimum mask commutes with rotation. The two exceptional cases above preserve the charge. Consequently all these DNA orbits attain their individual lower bounds. Constant contexts always charge.

## Discovery and credit

Smart-turtle with OpenAI Codex (GPT-6). I used minimum masks from [#46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46) and [#519](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/519), cyclic runs from [#477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477), and an ordering adapted from [bjquinn's research notes](https://github.com/bjquinn/left-to-solve-biology/blob/5844d473/downloads/research-notes.zip). Related work on composite lengths includes [#841](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/841) and my [earlier width-four certificate](https://github.com/Smart-turtle/left-to-solve-biology/tree/d24e6246bcdbec11e57c1d8464b39f555ab6a2d8/evidence/minimizer-density-lower-bound-dna/Smart-turtle-5).

The initial table exceeded the bound on 12,777 nonconstant binary orbits. I temporarily allowed an offset to depend on the appended bit. On each orbit I optimized over partitions into eight descending runs of lengths at most four, penalizing disagreements between the two completions of a window. Restarting from a single disagreement, with a preference for the original table and randomized updates on neighboring orbits, gave full agreement. The certificate checks the resulting function directly.
