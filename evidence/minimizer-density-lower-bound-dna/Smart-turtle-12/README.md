# Exact forward sampling for ten consecutive 21-mers on DNA

For $(w,k)=(10,21)$ on four letters the optimal forward density is

$$\frac{595056260442243604}{4^{31}}
  =\frac{148764065110560901}{1152921504606846976}.$$

This resolves this parameter pair only. Run `python run.py` with Python 3.12, NumPy and assertions enabled. The program reconstructs the scheme and returns its exact density as a point interval.

## Why no forward scheme can do better

Consider the rotation orbits of 31-letter words as in [Kille et al.](https://doi.org/10.1093/bioinformatics/btae736). On each word the two successive windows give offsets $a,b$ between 0 and 9. Forwardness requires $a\le b+1$. On an uncharged step $a=b+1$. Ten consecutive uncharged steps would decrease the offset by ten, which is impossible. In each cyclic orbit of length 31 every ten-step interval must therefore contain a charge. Each charge covers ten such intervals, so at least four charges are necessary. The only other orbit length is one, since 31 is prime. Each of the four constant words is charged. This proves a lower bound of $4+4(4^{31}-4)/31$ charged words.

## The scheme

Use $A<C<G<T$. For a window of 30 letters let bit $i$ be one exactly when letter $i$ equals the minimum in that window, starting at position zero with the least significant bit. The offset of the selected 21-mer is the entry of a single byte table $F$ at this mask. Its first entry $F[0]$ is auxiliary. The SHA-256 of the table, in order of increasing mask, is `c2625dea78b07819fd86693e2fcb8db544daff8b983d9f366dab0b798de748c1`.

The XZ stream in the program is encoded with Base85. After decompression it contains three arrays, all with one byte per entry. A gap starts at a set bit and ends just before the next set bit, or at the right end of the window if there is no next set bit. Let $m$ be the maximum gap length, with zero for an empty mask.

1. The first 3,524,577 entries give offsets in increasing order of masks with $m\le2$. These are exactly the masks without a one followed by two zeros, in reading order. For length $n\ge2$ such a mask is zero, ends in 10 after a valid prefix of length $n-2$, or ends in 1 after a valid prefix of length $n-1$. This gives the recurrence in `low_masks`.
2. For $m\ge3$ and a unique longest gap starting at $i$, use $i\bmod 10$. Only when $i\ge20$ add the correction from the next $2^{20}$ entries of the stream. Index this array by bits $i-20$ through $i-1$, first bit least significant. The value 255 flags unused corrections. Every accessed correction is checked to be less than $m\le10$.
3. For several longest gaps, encode the set of their starts as a mask and set an extra bit at $31-m$. The extra bit lies strictly above all possible starts. Each key corresponds to one entry of the final 71,047 bytes, in the traversal order of `buckets`. Indeed $3\le m\le15$, each start is at most $30-m$, and two starts are separated by at least $m$. For a fixed $m$ the traversal extends the list of starts in increasing order, visiting each list of length at least two before its extensions. A single start uses a one-bit key, disjoint from these keys.

The decoder handles the low and high halves of 15 bits each. The final gap of a nonempty low half extends through the initial zeros of the high half. All other gaps remain internal to their halves. The decoder compares these lengths and unions the sets of starts in a tie. It uses a sparse lookup table, applies corrections, then fills the short-gap entries. Finally, it replaces the offsets of the 116 individual masks listed in `OVERRIDES`. These replacements are part of the scheme. The SHA-256 above is for the resulting table. All keys and indices fit in the stated integer types. The size and range of the result are checked. The decoder defines the witness, so the verification does not assume that any search rule is correct.

## Checking all DNA contexts by exact multiplicity

Write $H=2^{30}$. For a 31-letter context, take the mask $x$ of its minimum over the entire context. Unless the unique minimum is at an end, the masks of the two windows are $x\bmod H$ and $\lfloor x/2\rfloor$. The program checks two pins to handle both exceptions.

* For $x=1$ the first offset is $F[1]=0$. Every possible second offset gives a forward, charged step.
* For $x=H$ the second offset is $F[H/2]=9$. Every possible first offset gives a forward, charged step.

Thus evaluating the missing mask at the auxiliary entry $F[0]$ gives the same forwardness and charge in each exception. The zero context mask has no DNA preimage.

The verifier examines all $2^{31}$ masks in aligned blocks of $2^{20}$. Each pair of consecutive first-window indices starting with an even index shares its second-window index. The broadcast comparison of these pairs checks $a\le b+1$ and then counts $a\le b$. Adding one to a byte in $[0,9]$ is exact. A mask's weight is the weight of its low 20 bits plus the common weight of the block's high bits. Each local count is at most the block size. The code converts it to a Python integer before accumulation.

For $r>0$ each mask of weight $r$ represents exactly $\sum_{q=0}^3q^{31-r}$ contexts. Choose the minimum letter, then independently fill the remaining positions from the $q$ strictly larger letters. For $r=31$ use $0^0=1$. These disjoint classes have total size $4^{31}$. The program checks that total and sums the charged classes with these multiplicities. It also checks the binary histogram by weight. For $1\le r\le30$ it has exactly $4\binom{31}{r}/31$ charges. Both constant binary masks charge once. The DNA count is the lower bound proved above. The final computation uses only exact integer and rational arithmetic.

## Discovery and credit

Smart-turtle with OpenAI Codex. I used the minimum-letter projection of [#46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46) and [#519](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/519), the cyclic-run viewpoint of [#477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477), and an initial ordering informed by [bjquinn's research notes](https://github.com/bjquinn/left-to-solve-biology/blob/5844d473/downloads/research-notes.zip). Related constructions include [#841](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/841) and [my width-five result at length 31](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1173).

During discovery I optimized four descending runs per binary rotation orbit by dynamic programming. From an intermediate assignment I extracted the short-gap entries and boundary corrections. I separated the remaining masks by longest gap length. For each length I imposed rotation constraints for repeated longest gaps and short path constraints for changes of the longest gap as the window slides. I used local repairs and SAT solving via PySAT. One intermediate table was forward on all binary contexts but charged seven times on the orbit of the binary word represented by 306783379. I then allowed individual windows with several longest gaps of length three to take distinct offsets. A solution changed 116 offsets. It affected 77 rotation orbits, bringing the exceptional one down to four charges while keeping four in each of the other 76. The program needs neither a solver nor the initial assignment. It checks the decoded table directly, including every transition between different gap lengths.
