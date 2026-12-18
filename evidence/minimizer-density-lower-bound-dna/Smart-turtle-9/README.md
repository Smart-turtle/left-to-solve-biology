# Exact forward sampling for three consecutive 28-mers on DNA

**Result.** For $(w,k)=(3,28)$ over four letters the minimum density is
$1636404716216169904/4^{31}=102275294763510619/288230376151711744$.
This establishes one parameter pair. Run `python run.py` with Python 3.12, NumPy and assertions enabled. The output is a point interval.

## The lower bound and a binary certificate

Use the circular argument of [Kille et al.](https://doi.org/10.1093/bioinformatics/btae736). A window chooses an offset in $\{0,1,2\}$. A forward step from offset $a$ to $b$ satisfies $a\le b+1$, with a charge if $a\le b$. On an uncharged step the offset drops by exactly one. Three consecutive uncharged steps are impossible. Thus in a rotation orbit of length $p$ there are at least $\lceil p/3\rceil$ charges, by counting the $p$ cyclic intervals of length three with multiplicities. The prime $31$ gives four constant orbits of length one and $(4^{31}-4)/31$ orbits of length 31. This proves the lower bound $4+11(4^{31}-4)/31$ on the number of charged contexts.

Order the alphabet $A<C<G<T$. In each 30-letter window mark every position whose letter equals the window minimum. Number bits from the low end, so that the first position contributes $2^0$. For mask $u$ choose offset $F[u]$. The dummy entry at index zero is never queried by the scheme.

## Coding the function

After Base85 and XZ decoding, each byte contains eight consecutive indicator bits, least significant bit first. Reverse the high twelve bits of the 30-bit index to put the indicators in ordinary order. This is an involution and preserves the position in each byte.

Start with $F[u]=2$ for the marked indices and $F[u]=0$ otherwise. For any 31-bit word $x$ write $m(x)=x\bmod 2^{30}$ and rotate it by $R(x)=\lfloor x/2\rfloor+2^{30}(x\bmod 2)$. Marks are read at $m(x)$. From each marked word walk up to six steps, stopping before the next marked word. If step 1 is reached, set $F[m(Rx)]=1$. If step 4 is reached, set $F[m(R^3 x)]=1$. If step 6 is reached, set $F[m(R^5 x)]=1$. Only unmarked positions can be assigned 1. Thus the marks remain fixed and repeated writes agree. The same index can arise in different orbits. All writes apply to one common table.

This rule defines a concrete function. We need no assumption that recovering offsets from the marks works for other tables. The program checks the digest of this reconstructed function and directly verifies its mathematical properties.

## Why the finite check covers DNA

For a 31-letter context let $x$ be the mask of its minimum and set $H=2^{30}$. Normally the two windows have masks $u=x\bmod H$ and $v=\lfloor x/2\rfloor$. There are two exceptions.

* If $x=1$, the first offset is $F[1]=0$. Any possible offset in the second window gives a forward, charged step.
* If $x=H$, the second offset is $F[H/2]=2$. Any first offset gives a forward, charged step.

Thus in both cases using the dummy entry in the missing window gives the correct charge and forwardness. The program checks the two pins. The mask $x=0$ represents no context and is omitted from the DNA count.

The verifier takes all $2^{31}$ binary masks in blocks. Each successive pair of first-window indices $2j,2j+1$ in a block shares one second-window index. The code compares both first offsets to this same second offset. Values lie in $[0,2]$, so adding one in unsigned bytes is exact. For each number $r$ of marked positions, `histogram` counts the charged masks of weight $r$, using the low 20 bits and the fixed high bits in each block. All additions to the final sums use Python integers.

For $1\le r\le31$, one such mask represents
$\sum_{q=0}^{3}q^{31-r}$ DNA contexts. For each possible minimum there are $q$ strictly larger letters to use freely at the unmarked positions. We count $0^0=1$. The resulting number of charged DNA contexts equals the lower bound above.

As a second justification, the binary charge count including the dummy loop is $2+11(2^{31}-2)/31$. Thus every nonconstant binary orbit has exactly eleven charges. Every nonconstant DNA context also has a nonconstant mask. Both orbits have length 31, and projection of the context onto its minimum mask commutes with rotation. The two exceptional cases above preserve the charge. Consequently all these DNA orbits attain their individual lower bounds. Constant contexts always charge.

## Discovery and credit

Smart-turtle with OpenAI Codex. I used minimum masks from [#46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46) and [#519](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/519), cyclic runs from [#477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477), and an ordering adapted from [bjquinn's research notes](https://github.com/bjquinn/left-to-solve-biology/blob/5844d473/downloads/research-notes.zip). Related work on composite lengths includes [#841](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/841) and my [earlier width-four certificate](https://github.com/Smart-turtle/left-to-solve-biology/tree/d24e6246bcdbec11e57c1d8464b39f555ab6a2d8/evidence/minimizer-density-lower-bound-dna/Smart-turtle-5).

I also used my [(7,22) certificate](https://github.com/Smart-turtle/left-to-solve-biology/tree/0ade5a9f1c9e6ccb6e3961b0a1fc55d39b1dff6f/evidence/minimizer-density-lower-bound-dna/Smart-turtle-8) for length 29. The first table here had 62,748 nonconstant binary orbits above the lower bound. I temporarily allowed each offset to depend on the appended bit. The eleven descending runs of an optimal nonconstant binary orbit have lengths at most three. The sum of their deficits from three is two. I enumerated the placements of these runs and optimized the starting heights separately. To reconcile the two copies of each window, I used local updates and combined assignments by cuts on the graph of shared windows. I reverted some single entries and adjacent pairs to their original values while keeping all constraints, then preserved just the positions with value 2. Decoding the resulting bitmap changed 4,283,194 entries while preserving optimality, as checked from scratch. Only the resulting common function is used in the proof.
