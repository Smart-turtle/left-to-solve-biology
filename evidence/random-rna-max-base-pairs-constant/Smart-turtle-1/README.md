# A higher certified lower bound for the uniform random RNA matching constant

For [the LTS problem](https://lefttosolve.com/biology/p/random-rna-max-base-pairs-constant), I obtain

$$
\frac{1788}{5008}\le\beta\le\frac12 .
$$

The improvement over $357/1000$ is exactly 9/313000. The upper bound just counts endpoints. This submission does not address the best upper bound or determine the exact constant.

## Contribution and attribution

I adapted the two-ended policy and program of [mrcoven94, #1004](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1004), in particular the [implementation](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/d6a59fe9b244a5374bf1b1d35d5b4aa2fcda0775/evidence/random-rna-max-base-pairs-constant/mrcoven94-22/run.py) and its [recurrences](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/d6a59fe9b244a5374bf1b1d35d5b4aa2fcda0775/evidence/random-rna-max-base-pairs-constant/mrcoven94-22/README.md). The original file header uses the internal label mrcoven94-15. The linked evidence folder in #1004 is mrcoven94-22. This builds on the local and outer policies in #798, #752, #645, #638, #604, #565, #512, #471, #333, #243 and #139. See also #1039 for another certificate at the old lower endpoint.

The new step is to change the integer rewards jointly. Increasing the cost per base at fixed scale 5000 would move the requested rate in increments of 0.0002. Instead, the program uses $D=5008$ per pair and charges $\mu=1788$ per consumed letter. The exact inequality $1000\mu>357D$ makes this a strictly harder drift target. Averaging is rounded down at intermediate decisions, so the whole policy and potential must be rebuilt. A positive average slack of the old table alone would not justify the improvement.

Run python -I run.py with NumPy installed. All local tables and the entire potential are constructed during the run. The last line gives the interval in exact arithmetic. The calculation rejects disabled assertions. The local acceptance sweep was 17, with minimum slack zero and total slack 129924765. Only the minimum enters the certificate.

## Model and proof principle

For a word $s$ let $N(s)$ be the largest number of disjoint noncrossing arcs with endpoints at least four indices apart and ordered labels AU, UA, CG, GC, GU or UG. The letters are independent and uniform on A, C, G, U. Concatenating matchings gives superadditivity in expectation. The bound $N(s)\le |s|/2$ then gives the limit $\beta$ by Fekete's lemma.

A state consists of two seven-letter buffers $L,R$, both written from the outside towards an unread central interval. We may reveal either end of that interval, chosen from the history. The next symbol is still conditionally uniform. For an action emitting $p$ pairs and permanently consuming $d$ positions, count $Dp-\mu d$. Revealing a symbol and keeping it in a buffer has zero cost. At every reveal use the integer lower expectation

$$
A(g)=\left\lfloor\frac{g(A)+g(C)+g(G)+g(U)}4\right\rfloor .
$$

An attainable value below means a lower bound on the expected payoff, possibly including a terminal potential. Maximization preserves attainability because choices use only exposed symbols. Downward rounding also preserves it, including for negative payoffs.

Maintain the original order of live positions, with any earlier closed regions completely processed. A pair spanning a closed region encloses it, and a pair on one side is disjoint from it. Gaps in the live order only increase physical distances. No processed endpoint returns to the live list.

## Finite building blocks

The exact table for words of length at most 13 is computed by splitting on the first letter. Either leave it unmatched, or pair it with a compatible letter at index at least four (zero-based) and sum the two independent interior and suffix scores plus one. Write $B(s)=DN(s)-\mu|s|$.

The local table $J(s)$ consumes the entire known word and all fresh letters it requests. Its block always contains at least five letters. Initially at length 13 take $B$. At each smaller positive length take the rounded expectation after appending a letter, allowing a maximum with $B$ only from length five onwards. The following refinements retain the old option.

* The table $F(X,Y)$ consumes the two displayed pieces around an already completed block of at least five letters. The prefix length $c$ is at most 10 and the suffix length is at most $\min(13-c,11)$. It may reveal further suffix letters up to this cap. It can forget the gap and use the direct score or the previous local table on the concatenation. With nonempty $X$ it may also drop its last letter for cost $\mu$, or match it to the $j$-th letter of $Y$ and process the remaining gap. The latter adds $D-(j+1)\mu$ plus the pair reward from an exact fold on the first $j-1$ letters of $Y$. The intervening block ensures adequate separation. A further option first completes $Y$ using the previous $J$, then processes $X$ around the enlarged block with the previous pass's $F(X,\varnothing)$. This explains why the two payoffs can be added without reading a letter twice.
* Extend the local decision to lengths 14 through the pass cap $K_i$. One can stop a suffix by the current frozen $J$ and process the prefix with $F$, or fold an interior block of at least five letters directly and process both outer pieces with $F$. Only the lengths offered in the code are required. Below the cap one can reveal another symbol. Average the length-14 decisions back to length 13, maximize with the earlier policy and propagate to shorter prefixes. Each batch uses a frozen source for its suffix lookups. Thus later batches may use the resulting policies without circular dependence.

These recurrences are finite. In the gap table an action either reduces the prefix, increases the known suffix at fixed prefix, stops, or uses older tables. In the extension, revealing increases the word length up to a fixed cap. The eleven passes have caps 14, 15, 15 and eight copies of 16, each in 16 batches.

## The outer certificate

For fixed integer potential $H$ let $U(L,R)$ be the best refill lower expectation for buffers of sizes at most seven. Its terminal value at full size is $H$. Otherwise choose an incomplete side and average after adding one letter. Start a step by exposing one letter on either side, orienting the longer side as $L$ of length eight. The following are legal choices.

1. Remove one of its first four positions and pay $\mu$.
2. Pair the first position of one side with one of the first four of the other. Discard any positions outside the arc, charge for all consumed letters and refill. All remaining live letters are inside this arc. The unread interval guarantees separation.
3. Fold a prefix of length five or seven with $B$ and refill.
4. Save a prefix $X$ of at most four positions of $L$ and process the rest of $L$ by $J$. To the right of this closed block reveal a new piece $Y$ of length $\min(7-|X|,5)$ when $X$ is nonempty. Either refill with $XY$ as the buffer, discard the last saved position, or pair it with a compatible position of $Y$, consuming the preceding letters of $Y$ as well. On either reduction replenish the piece for the smaller saved prefix. With empty $X$ refill directly. Each such new arc encloses the closed block.

Let $T(H)$ maximize the two initial reveal expectations after these choices. The evaluator uses exactly the payoffs above and floors conditional averages. The shortened warm-up sweeps and any trial updates merely propose $H$. Acceptance requires a read-only full sweep and **every** entry of $T(H)-H$ to be nonnegative.

Exchanging the buffers corresponds to reversal. The simultaneous letter permutation $(A\,C)(G\,U)$ preserves compatibility. For $k=4^7$ buffer words, the four operations have fixed point counts $k^2,k,0,k$. Thus there are $(k^2+2k)/4=67,117,056$ orbits. Normalizing the first leading digit to even leaves two cases according to the parity of the other leading digit. Normalize the latter word separately for indexing, and sort the two indices. Equal parity uses the upper triangle including the diagonal. Unequal parity uses the reflected triangle with a one-row offset. This fills an $8193$ by $8192$ rectangle. For any other orientation transport a maximizing policy back by the inverse symmetry.

## Passing to an arbitrarily long word

Let $b_i,f_i$ bound fresh reads of the local and gap procedures. Start with $b_0=12$. The sum of the positive-prefix suffix caps is 74. At the first pass add 11 reads and the base policy allowance, giving $f_1=97$. Later the two old policies in a gap cost at most $f_{i-1}+b_{i-1}$ reads, also covering the zero-prefix option. Each extension batch adds at most $K_i-1$ reveals plus the current gap allowance. Hence

$$
f_i=74+f_{i-1}+b_{i-1}\quad(i>1),\qquad
b_i=b_{i-1}+16(K_i-1+f_i).
$$

The returning outer gap takes at most $7+5+5+4+3=24$ reads. Together with the initial reveal this gives $R=b_{11}+25=6396212664082309$ fresh letters as a conservative step bound.

Expose the first and last seven letters. Begin another step only with at least $R+4$ unread letters. Each completed step consumes exactly as many positions as it reveals, since the two full buffers are restored. It consumes at least one. The step count is bounded by $n$ and at least four central letters remain. At termination the number of unused positions is at most $R+18$. Write $P$ and $C$ for total pairs and consumed positions. Conditional on the past, the expected increment in payoff plus potential is nonnegative by the verified inequality. Filling stopped steps with zero increments and summing gives

$$
D\,\mathbb E P \ge \mu\,\mathbb E C-\operatorname{osc}(H)
\ge \mu(n-R-18)-\operatorname{osc}(H).
$$

The constructed arcs form a valid matching. Divide by $Dn$ and take the limit to conclude.

## Arithmetic

The score arrays are small nonnegative counts. The verifier checks extrema for signed 16-bit payoffs and uses signed 32-bit sums for four-way averages and differences. In the gap maxima a candidate below -32768 may be replaced by -32768 because the direct or dominating option is at least $-13\mu>-32768$. Thus clipping such a losing option cannot increase the maximum. Initialization of a trial potential may be clipped freely. The minimum of each final difference block is computed in widened arithmetic. Totals are diagnostics only. Independent scalar controls exercise both orientations, gap moves, short recurrences and compressed indexing. No statistical test is used for the limiting inequality.
