# Exact forward sampling for six consecutive 25-mers on DNA

**Result.** For $(w,k)=(6,25)$ over four letters the minimum density is
$892584390663365404/4^{31}=223146097665841351/1152921504606846976$.
This establishes one parameter pair. Run `python run.py` with Python 3.12, NumPy and assertions enabled. The output is a point interval.

## The lower bound and a binary certificate

Use the circular argument of [Kille et al.](https://doi.org/10.1093/bioinformatics/btae736). A window chooses an offset in $\{0,1,2,3,4,5\}$. A forward step from offset $a$ to $b$ satisfies $a\le b+1$, with a charge if $a\le b$. On an uncharged step the offset drops by exactly one. Six consecutive uncharged steps are impossible. Thus in a rotation orbit of length $p$ there are at least $\lceil p/6\rceil$ charges, by counting the $p$ cyclic intervals of length six with multiplicities. The prime $31$ gives four constant orbits of length one and $(4^{31}-4)/31$ orbits of length 31. This proves the lower bound $4+6(4^{31}-4)/31$ on the number of charged contexts.

Order the alphabet $A<C<G<T$. In each 30-letter window mark every position whose letter equals the window minimum. Number bits from the low end, so that the first position contributes $2^0$. For mask $u$ choose offset $F[u]$. The dummy entry at index zero is never queried by the scheme.

## Recovering the offsets

The two byte strings are Base85-encoded XZ data. After decompression of the first stream take the final $2\cdot 2^{30-\mathrm{bits}}$ bytes as little-endian 16-bit indices, where `bits` is 11. The preceding bytes form a dictionary of $2^{\mathrm{bits}}$-bit blocks. For each index read that block from the dictionary. Concatenate in index order and read each byte low bit first. A set bit prescribes offset 5. The second stream selects among alternatives when filling the remaining offsets. The deterministic output of `unpack` is hashed and then tested on all binary masks.

On a charged step the increment $1+b-a$ lies in $[1,6]$. Otherwise it is zero. In any optimal orbit of length 31, the six positive increments sum to 31, so their deficits from six sum to five. At least one increment equals six and ends at offset 5.

Between successive visits to offset 5, let $n$ be the number of steps and $c$ the number of charges. The increments in this gap sum to $n$. Thus $6c-5\le n\le 6c$, which gives $c=\lceil n/6\rceil$. Only the last step can have increment six, hence $n\le 5c+1$. These inequalities give $c\le6$, $n\le31$. A single visit uses the entire orbit as its gap.

Read the bitmap on both completions of each window. Start all remaining entries at zero. For any gap of length $n>7$, at steps $6,11,16,\ldots<n$ take the maximum with the least nonnegative residue of $n-2$ modulo 5. Propagate the forward inequalities. For each gap with the wrong charge count enumerate forward paths from 5 back to 5 with no interior 5 and with $\lceil n/6\rceil$ charges. Keep those dominating the current entries and take their pointwise minimum. When this minimum fails the charge test, consume one hint byte in order of increasing 31-bit start word within the round. In `CLASSES[n]` a pair $[i,d]$ tests whether the offset at step $i$ is at least $d$. The hint records these test outcomes low bit first. Take the minimum again among the retained paths with the indicated outcomes.

Combine proposed increases of the same entry by maximum, propagate the forward inequalities, and revisit gaps touching changed entries. All batches in a round read the same table. Both completions access a single offset at each 30-bit index. These rules only need to reconstruct this particular table. The mathematical tests below do not depend on a general decoding theorem.

## Why the finite check covers DNA

For a 31-letter context let $x$ be the mask of its minimum and set $H=2^{30}$. Normally the two windows have masks $u=x\bmod H$ and $v=\lfloor x/2\rfloor$. There are two exceptions.

* If $x=1$, the first offset is $F[1]=0$. Any possible offset in the second window gives a forward, charged step.
* If $x=H$, the second offset is $F[H/2]=5$. Any first offset gives a forward, charged step.

Thus in both cases using the dummy entry in the missing window gives the correct charge and forwardness. The program checks the two pins. The mask $x=0$ represents no context and is omitted from the DNA count.

The verifier sets single-thread limits before importing NumPy. It takes all $2^{31}$ binary masks in blocks. Each successive pair of first-window indices $2j,2j+1$ in a block shares one second-window index. The code compares both first offsets to this same second offset. Values lie in $[0,5]$, so adding one in unsigned bytes is exact. For each number $r$ of marked positions, `histogram` counts the charged masks of weight $r$, using the low 20 bits and the fixed high bits in each block. All additions to the final sums use Python integers.

For $1\le r\le31$, one such mask represents
$\sum_{q=0}^{3}q^{31-r}$ DNA contexts. For each possible minimum there are $q$ strictly larger letters to use freely at the unmarked positions. We count $0^0=1$. The resulting number of charged DNA contexts equals the lower bound above.

As a second justification, the binary charge count including the dummy loop is $2+6(2^{31}-2)/31$. Thus every nonconstant binary orbit has exactly six charges. Every nonconstant DNA context also has a nonconstant mask. Both orbits have length 31, and projection of the context onto its minimum mask commutes with rotation. The two exceptional cases above preserve the charge. Consequently all these DNA orbits attain their individual lower bounds. Constant contexts always charge.

## Discovery and credit

Smart-turtle with OpenAI Codex. I used minimum masks from [#46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46) and [#519](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/519), cyclic runs from [#477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477), and an ordering adapted from [bjquinn's research notes](https://github.com/bjquinn/left-to-solve-biology/blob/5844d473/downloads/research-notes.zip). Related work on composite lengths includes [#841](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/841) and my [earlier width-four certificate](https://github.com/Smart-turtle/left-to-solve-biology/tree/d24e6246bcdbec11e57c1d8464b39f555ab6a2d8/evidence/minimizer-density-lower-bound-dna/Smart-turtle-5).

I used my [length-31 construction for width five](https://github.com/Smart-turtle/left-to-solve-biology/tree/3862aead151eff3f8be0df765a9086a6ab23cf41/evidence/minimizer-density-lower-bound-dna/Smart-turtle-10) for comparison. The initial ordering here left 149,855 nonconstant binary orbits with too many charges. During search I temporarily let the two completions of each window use different offsets. For each orbit I optimized six descending runs of length at most six by dynamic programming over the cumulative deficit from maximal length. I used local updates and graph cuts to combine whole orbit assignments. After reaching agreement, I restored selected entries to their initial values in single moves or pairs, keeping the orbit counts optimal. I encoded a bitmap of the positions with offset 5 and auxiliary hints. The recovered table is checked from scratch. The final certificate only uses the single common table recovered by the program.
