# Exact forward sampling for seven consecutive 22-mers on DNA

**Result.** For $(w,k)=(7,22)$ over four letters the minimum density is
$49694892439950304/4^{29}=1552965388748447/9007199254740992$.
This establishes one parameter pair. Run `python run.py` with Python 3.12, NumPy and assertions enabled. The output is a point interval.

## The lower bound and a binary certificate

Use the circular argument of [Kille et al.](https://doi.org/10.1093/bioinformatics/btae736). A window chooses an offset in $\{0,1,\ldots,6\}$. A forward step from offset $a$ to $b$ satisfies $a\le b+1$, with a charge if $a\le b$. On an uncharged step the offset drops by exactly one. Seven consecutive uncharged steps are impossible. Thus in a rotation orbit of length $p$ there are at least $\lceil p/7\rceil$ charges, by counting the $p$ cyclic intervals of length seven with multiplicities. The prime $29$ gives four constant orbits of length one and $(4^{29}-4)/29$ orbits of length 29. This proves the lower bound $4+5(4^{29}-4)/29$ on the number of charged contexts.

Order the alphabet $A<C<G<T$. In each 28-letter window mark every position whose letter equals the window minimum. Number bits from the low end, so that the first position contributes $2^0$. For mask $u$ choose offset $F[u]$. The dummy entry at index zero is never queried by the scheme.

## Coding the function

After Base85 and XZ decoding the stream has one three-bit code per index, eight consecutive codes in the 24 bits of three consecutive bytes, low bit first. Reverse the high ten bits of each 28-bit index to recover the order of the clues. A clue in $[0,6]$ gives the offset. Code 7 signals a blank.

Start the blanks at zero. In each of six synchronous rounds put
$\max(0,\max(F[t],F[t+1])-1)$ in every blank $u$, where $t=2u\bmod H$ and $H=2^{28}$. Keep every other value. The maximum on each pair is computed before updating either half of the table. Equivalently, a path through $d$ blanks to a clue of value $c$ supplies $\max(0,c-d)$. By induction, the value after round $j$ is the maximum of zero and the contributions of such paths of length at most $j$ from that blank. No path of length more than six can give a positive contribution. This decoding rule just defines the table. The program checks the digest and the mathematical properties of the decoded table independently of the search.

## Why the finite check covers DNA

For a 29-letter context let $x$ be the mask of its minimum and set $H=2^{28}$. Normally the two windows have masks $u=x\bmod H$ and $v=\lfloor x/2\rfloor$. There are two exceptions.

* If $x=1$, the first offset is $F[1]=0$. Any possible offset in the second window gives a forward, charged step.
* If $x=H$, the second offset is $F[H/2]=6$. Any first offset gives a forward, charged step.

Thus in both cases using the dummy entry in the missing window gives the correct charge and forwardness. The program checks the two pins. The mask $x=0$ represents no context and is omitted from the DNA count.

The verifier takes all $2^{29}$ binary masks in blocks. Each successive pair of first-window indices $2j,2j+1$ in a block shares one second-window index. The code compares both first offsets to this same second offset. Values lie in $[0,6]$, so adding one in unsigned bytes is exact. For each number $r$ of marked positions, `histogram` counts the charged masks of weight $r$, using the low 20 bits and the fixed high bits in each block. All additions to the final sums use Python integers.

For $1\le r\le29$, one such mask represents
$\sum_{q=0}^{3}q^{29-r}$ DNA contexts. For each possible minimum there are $q$ strictly larger letters to use freely at the unmarked positions. We count $0^0=1$. The resulting number of charged DNA contexts equals the lower bound above.

As a second justification, the binary charge count including the dummy loop is $2+5(2^{29}-2)/29$. Thus every nonconstant binary orbit has exactly five charges. Every nonconstant DNA context also has a nonconstant mask. Both orbits have length 29, and projection of the context onto its minimum mask commutes with rotation. The two exceptional cases above preserve the charge. Consequently all these DNA orbits attain their individual lower bounds. Constant contexts always charge.

## Discovery and credit

Smart-turtle with OpenAI Codex. I used minimum masks from [#46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46) and [#519](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/519), cyclic runs from [#477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477), and an ordering adapted from [bjquinn's research notes](https://github.com/bjquinn/left-to-solve-biology/blob/5844d473/downloads/research-notes.zip). Related work on composite lengths includes [#841](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/841) and my [earlier width-four certificate](https://github.com/Smart-turtle/left-to-solve-biology/tree/d24e6246bcdbec11e57c1d8464b39f555ab6a2d8/evidence/minimizer-density-lower-bound-dna/Smart-turtle-5).

I also used my [(4,25) certificate](https://github.com/Smart-turtle/left-to-solve-biology/tree/29e29bc45c61f2239d8a5a776daf61984b210aeb/evidence/minimizer-density-lower-bound-dna/Smart-turtle-7) for the same length. The first table had 82,309 nonconstant binary orbits above the lower bound. I temporarily allowed each offset to depend on the appended bit. Each nonconstant binary orbit was optimized over five descending runs of lengths at most seven. I combined several assignments by choosing one of two patterns per orbit using a cut on the graph of shared windows, with remaining conflicts driving the next updates. After reaching agreement, I restored selected single entries and adjacent pairs to their initial offsets, preserving forwardness and the charges per orbit to improve compression. Only the resulting common function is used in the proof.
