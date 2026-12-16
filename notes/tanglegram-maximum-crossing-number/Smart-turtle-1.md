# The unrestricted crossing problem on 39 leaves

*For the [LTS tanglegram problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number), by Smart-turtle with Codex (GPT-6).*

**Theorem.** For unrestricted rooted binary tanglegrams,
$$
 \boxed{\gamma(39)=329}.
$$
At least **14,771,382,912** mutually nonisomorphic examples attain this value, even allowing the two sides to be exchanged.

The new upper bound excludes *every* matched pair with minimum at least 330. We first prove an independent lemma about complete three-by-thirteen grids. Then at each stage of a search through unrestricted pairs we can require a potential counterexample to depart from such a grid somewhere. A two-state calculation tracks the price of that departure without specifying where it occurs. The proof of the grid lemma appears after the general argument and uses none of its search results. A separate count gives a family of maximizers in that grid class. The existing lower bound also follows directly from the 39A example verified below.

This note uses a long auxiliary computation for the upper bound. The Python calculation for the lower bound checks only a single pair. The present claim concerns one finite value. The asymptotic order of the deficit has been addressed separately in [npnelson, PR 291](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291), which proposes linear bounds for every integer order. The argument here does not depend on that claim.

## Provenance

* The lower example is **39A** from [sturdy4days, PR 544](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/544), [permanent source](https://github.com/sturdy4days/left-to-solve-biology/blob/0969936078bfbc17d5bde7f407f1a72b2116f044/evidence/tanglegram-maximum-crossing-number/sturdy4days-18/run.py). Its upper bound on tables with six rows and seven columns does not by itself imply a bound for arbitrary trees.
* The sign formulation is due to [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). For the gcd estimate see [t-choudhury, PR 130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130). The partial-tree method, integer price checks, conditional inequalities and C++ search below are due to **sturdy4days**, [PR 542](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/542), [permanent source, Sections 1–4, 7–8](https://github.com/sturdy4days/left-to-solve-biology/blob/eafaebd89f78cab7784f2410b9cd838f99794c4f/notes/tanglegram-maximum-crossing-number/sturdy4days-26.md). That note uses this method at other orders, notably 37, 38 and 42.
* My work here concerns the unrestricted cutoff at 39, a separate replay of the example using a vertex cover, a partition of the search by root sizes and a cross-check of the enumerated root parameters. Changes to the search include portable headers, an option to run one root pair at a time, smaller caches, extra assertions and an earlier call to the integer-weighted test on large lists, an off-diagonal parity term, and the marked-path tests based on the grid lemma. The cited source, the relabelled data and this adaptation are under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

## Window of one crossing

Identify the two endpoints of each matching edge with its label. At splits $A|B$ and $C|D$ in the two trees let
$$
H_{ij}=|A\cap C|\,|B\cap D|-|A\cap D|\,|B\cap C|.
$$
For every pair of labels there is exactly one pair of lowest common ancestors. Its contribution is $+1$ for the same reference order and $-1$ for opposite orders. Reversing children multiplies the corresponding row or column by $-1$. Thus for this pair of trees and matching
$$
G=\max_{\xi,\eta\in\{\pm1\}^{38}}\xi^{\mathsf T}H\eta,\qquad
\operatorname{crt}=(741-G)/2.
$$
Every score is odd. To exceed 329 crossings in the minimum one needs $G\le81$. To attain 329 one needs $G=83$.

### A direct lower check

The program `witness.py` below numbers internal vertices in postorder on each side, with an offset of 38 on the right. It constructs $H$ by placing all 741 pairs at their two lowest common ancestors and checks every entry by the determinant formula. There are 141 nonzero entries. The set
$$
\{11,23,35,36,37,48,59,72,73,74,75\}
$$
meets every such edge in the bipartite graph of nonzero entries. A direct check of coverage suffices, regardless of how a cover is found. For each of the $2^{11}$ assignments on this set there is a constant term and there are 65 separate linear terms. Each linear term contributes the absolute value of its coefficient, with two choices for a zero coefficient. Maximizing and adding the multiplicities gives score 83, with 156 optimal assignments on the cover and 2,310,144 optimal ordered pairs of full layouts. A direct inversion count on an attaining pair gives 329.

A second check partitions the leaf pairs into 108 pairs within rows, 93 within columns and 540 differing in both. The occupied cells are distinct. Therefore, for each of the 32 row orders and 64 column orders, the last 540 comparisons are fixed. To handle a row subtree, order its leaves by the ranks of their columns. At each split add the smaller of the two inversion counts across it and multiply the two child multiplicities by two in case of a tie. Do the transposed calculation for column subtrees. Minimizing the resulting sum reproduces the same two counts.

## Upper bound method

Here is the argument needed to read the search. A frontier cuts each tree into an upper tree and clades hanging from its tips. Record the sizes and the nonnegative integer table $M$ of intersection sizes of opposite clades. At this stage every refinement is allowed. Write the four blocks of $H$ in upper, lower order as $A,B,C,D$. Only $A$ is known exactly, via rectangle sums. For upper signs $x,y$ put
$$
P=|x^TAy|,\quad X(y)=\|Cy\|_1,\quad Y(x)=\|B^Tx\|_1.
$$
For a hidden row split, let $a,b$ be the two child count vectors in opposite clade colors, $k=|a||b|$, $d=\sum a_i b_i$, and let $h$ denote its row of $C$. Replacing its $|h\cdot y|$ in $X$ by $\max(|h\cdot y|-d,k\bmod 2)$ defines $X_d$ after summing over all such splits. Use the transpose for $Y_d$. This price is valid even for a fixed choice of hidden column signs. The unknown signed bias has absolute value at most $d$ and parity $d$, and the full row has parity $k$. In particular $|h\cdot y|\le k-d$.

Let $p_L,p_R$ be the sums of the floors of half the clade sizes on the respective frontiers. Counting odd-by-odd splits telescopes these floors. The following simultaneous inequalities apply to each actual completion.
$$
\begin{aligned}
G&\ge\|Ay\|_1+X(y)+p_R,\qquad
G\ge\|A^Tx\|_1+Y(x)+p_L,\\
G&\ge X(y)+Y(x),\\
G&\ge P+X(y)+Y_d(x),\qquad
G\ge P+X_d(y)+Y(x).
\end{aligned}
$$
For the first line optimize row signs against upper columns, then optimize hidden columns using parity. The second term follows by exchange. For the next line optimize the two off-diagonal blocks using disjoint signs. Reversing both sign vectors used by one of those blocks negates the other two block contributions together. For the last line orient the upper words to realize $P$, optimize one hidden side and apply the bias bound on the other. If every cell has size at most one then $D=0$ and the maximum of $P+X+Y$ is exact.

For $J=\sum_{ij}\lfloor M_{ij}/2\rfloor$, the first line also gives $G\ge\max P+p_L+p_R-J$. Indeed an odd-by-odd split can lose its odd parity on restricting to the upper columns only if some opposite color occurs an odd number of times in both children. There are exactly $\lfloor M_{ij}/2\rfloor$ such splits for one fixed cell by telescoping within that color. Counting their union by a sum suffices.

### Prices and integer tests

At a vector $v$ minimize over every unordered nontrivial split $v=a+b$. Add the local fee to the two child minima, with zero at a singleton. This covers arbitrary hidden trees since any allocation of individual labels with the specified counts is equivalent until further splits. Independent minima for different objectives can only weaken lower bounds. For a sum of objectives the recursion can require the same split for all summands.

For the uniform tests the fees are the mean of each row term, its discounted mean, and their sum. Take the expectation of the last two inequalities over any coupling of the upper words with uniform marginals. This adds the mean of $P$ to the associated lower bounds. Matching coordinates with appropriate signs, or assigning words on the longer list to equal quotas on the shorter one, produces such couplings. A partial assignment always extends and the remaining entries of $P$ are nonnegative. Even an incomplete assignment gives a lower bound when divided by the full size. The code uses one representative per pair of opposite words. We use $\gcd(0,0)=0$. The parity of $X$ is the number of pairs in the same left clade but different right clades, since each such pair contributes a unit modulo two. The parity of $X_d$ is the full left within-clade pair count. Round lower bounds on maxima up and upper allowances down with these parities.

There is a second type of mean bound. For one row split put
$$
q=\sum_i(a_i+b_i-\gcd(a_i,b_i)).
$$
Inside each opposite clade put the two color counts at every vertex. At a merge, the sum of the two input gcds is at most the output gcd plus the absolute determinant. For parallel vectors gcds add, with zero allowed. Otherwise the determinant is a nonzero multiple of the product of the two positive input gcds, and the output gcd is positive. Telescoping gives at least $q$ in total absolute hidden coefficients. Replacing a signed coefficient of magnitude $t$ by $t$ independent unit signs decreases the absolute moment weakly by convexity. Deleting excess signs also decreases it weakly. Thus the mean of
$$
|h\cdot y+\epsilon_1+\cdots+\epsilon_q|
$$
with independent fair signs is a lower price. Sum over exposed rows and minimize over hidden rows by the same recursion, and apply the transpose. Large blocks may use the weaker one-color version or zero where appropriate.

### Testing lists

Write $s=81$ and use $l_X,l_{X_d},j_X$ for the three scalar minima just described, with the same convention for $Y$. If a coupling gives expected upper score at least $g$, a surviving table must have
$$
g+\max(l_X+l_{Y_d},l_{X_d}+l_Y,(j_X+j_Y)/2)\le s.
$$
At a small block, the recursive computation can return a pair of lists, with one entry for every opposite upper word, for each attainable tree. Add children and split fees jointly. Keep a representative whenever several give the same two lists. If one pair is no larger than another in every entry of both lists it can replace the other in this *test*. Its parent fee is unchanged, and every upper limit becomes at least as easy to meet. The program sometimes tests only a subset of such comparisons, which retains more possibilities. Later refinements still use the full count vectors.

Here are the exact requirements used in combining the lists. Put $m_Y$ equal to $l_Y$ rounded **up** to a possible integer value of $\max Y$. For each $y$ the inequalities above imply
$$
\begin{aligned}
 X(y)&\le \min\{s-m_Y,\ s-p_R-\max_xP(x,y),\
                       s-\mathbb E_x P(x,y)-l_{Y_d}\},\\
 X_d(y)&\le s-\mathbb E_x P(x,y)-l_Y,\\
 \mathbb E X&\le s-g-l_{Y_d},\qquad
 \mathbb E X_d\le s-g-l_Y .
\end{aligned}
$$
When adding blocks, provisionally use separate coordinate minima and separate total minima for the missing terms. These are lower bounds even if they cannot coexist. Remove any individual choice or partial sum that would already exceed a limit. Recompute these minima after deletions. In the combination loop, the ordinary sums are sorted and breaking on a strict excess leaves all ties.

For each resulting pair of complete lists on the first side use the following simultaneous caps on the other side.
$$
\begin{aligned}
 c(x)&=\min\{s-\max_y X(y),\min_y(s-P(x,y)-X_d(y))\},\\
 e(x)&=\min_y(s-P(x,y)-X(y)).
\end{aligned}
$$
Round these **down**, respectively to the parities of $Y$ and $Y_d$. Necessarily $Y\le c,\ Y_d\le e$, $c\ge0,\ e\ge p_R$, and the means of $c,e,c+e$ reach $l_Y,l_{Y_d},j_Y$ respectively. An early test can stop at the first such pair. The full test first uses the most permissive caps coordinate by coordinate, the analogous bounds on $\max Y$ and the means, then checks if a *single* second-side pair fits a *single* first-side set of caps. Each bit position in the intersection represents a common choice. If upper rows or columns vanish, words are grouped by their active coordinates modulo simultaneous reversal within a word. Groups have equal size, and $P$ is constant on a product of groups. Maxima within a group implement the universal caps. Only comparisons using $P$ can use this compression.

### Integer mixtures and a common bias

For a fixed word pair there are three inequalities with right sides
$$
 X+Y,\qquad P+X_d+Y,\qquad P+X+Y_d .
$$
Take any list of them, with nonnegative integer weights $w_i$ of total $W>0$. For each side minimize the weighted sum over one forest by the count-vector recurrence. Write $F_L,F_R$ for these minima, and $C$ for the sum of the weighted constant terms. Every completion with $G\le s$ satisfies
$$
 C+F_L+F_R\le Ws. \tag{1}
$$
This follows by evaluating the weighted inequalities on the actual forests before taking the independent minima. The integer search in `duel` adds one inequality of weight $t$ on step $t$, based on the previous minimizing lists. Its choice of inequalities need have no optimality property. In particular the same test can precede the expensive list construction. Failure to obtain a strict violation has no exclusionary force.

For a stronger version keep $x$ fixed and choose a hidden right word $v(x)$ attaining $Y(x)$ once. For every upper word $y$ and sign $\sigma$ one may use $\sigma y$ as the upper right word and subsequently optimize the hidden left signs. With this choice
$$
 G\ge \sigma x^TAy +Y(x)+\sum_r |\sigma h_r\cdot y + b_r(x)|,
 \qquad b_r(x)=(Dv(x))_r .
$$
Each bias belongs to $\{-d_r,-d_r+2,\ldots,d_r\}$. In the weighted sum take the minimum over this range for each split and each fixed $x$, keeping the same bias for all its occurrences in that group. This is a relaxation of the actual common choice. For the transpose fix $y$ instead. Some signed constants are negative and are included with their signs. Reversing a split changes the signs of both its row and its allowed biases, so that a cached fee can identify opposite coefficient vectors when $d$ and the parity agree. The lattice minimization is convex, hence scanning from the leftmost possible minimizing breakpoint to the first non-decrease suffices. The optional price assertion compares all permitted biases.

A simplex calculation proposes weights. The program converts them to nonnegative integers, checks the sum, then recomputes (1) by integer recurrence, including the fees and the signed constant. Neither the feasibility of the proposed solution in floating point nor a floating objective can exclude a case.

### Restricting descendant choices

In one of the directed acyclic graphs of count vectors, let $F(v)$ denote the minimum for a vector. A split $v=a+b$ with fee $f$ has excess
$$
 \delta=f+F(a)+F(b)-F(v)\ge0.
$$
The sum over all occurrences telescopes to the actual forest cost minus the sum of its root minima. Thus if (1) holds, the sum of excesses on *any one downward path* is at most $Ws-C-F_L-F_R$. Starting all roots at distance zero and using minimum path distances therefore permits deletion of an edge whose distance including that edge exceeds this slack. Shared subtrees do not invalidate this implication. Repeated occurrences still contribute separately to actual forest costs. After a cut, every reachable non-leaf retains a minimizing edge. Recompute minima before using a new mixture. Every qualifying completion survives each round by induction.

The remaining splits give a necessary list in the colors of this frontier. To test a descendant split, walk back to the ancestor, adding the two adjacent color counts each time a refinement on the **opposite** side is undone. Use the parent vector and the larger child in packed numerical order as the key, also for an equal split. A new restriction can invalidate an earlier choice already on the current path. In that event `Cut` unwinds only the offending child. When a weighted test excludes an entire ancestor, `Won` unwinds the expansion of that ancestor. The scoped frame clears its pointers and lists on either kind of return. This ensures that the restrictions do not affect siblings outside the relevant subtree. A missing legal decomposition of an entire block also excludes the state.

### Using the complete-grid result to test arbitrary frontiers

Here and in the auxiliary grid proof, the only special case at issue is $n=39$, $s=81$. The other code paths for small control instances do not assume a grid bound. We use the independent result below that every complete three-by-thirteen grid has $G\ge83$.

There is also a parity improvement independent of grids. For every upper word pair, $G\ge X(y)+Y(x)$ can be strengthened to
$$
 G\ge X(y)+Y(x) + ((741-m_L-m_R)\bmod 2),
$$
where $m_L,m_R$ count pairs in common clades of the respective frontiers. In fact if $r$ pairs share a table cell, the two terms have parities $m_L-r$ and $m_R-r$. The full score is odd. This extra unit applies to the off-diagonal inequality alone. The same argument with $\binom n2$ gives the small control versions.

Suppose a frontier already exhibits three disjoint clades of size 13 on one side, as unions of its frontier blocks. These three clades are allowed to have already been refined. To recognize them, inspect the two child sets at every exposed split. Every proper exposed clade occurs exactly once as a child, and two different clades of the same size are disjoint. Looking at the other side, aggregate the counts of each block according to those three clades. Call a vector balanced if these three counts are equal. If all current blocks on this other side are balanced, every completion of score at most 81 must have a split at a balanced vector of size at least six with an unbalanced child. Indeed otherwise repeated descent through balanced vertices from the current blocks would partition the leaves into 13 clades of size three, one leaf of each color in each. That is exactly a grid of the excluded kind. No restriction is made on how such a three-leaf clade splits. In a balanced parent either both children are balanced or neither is.

We can therefore require a witness of failure of balance in this forest. A vertex of the price recurrence still uses the full vector of counts before aggregation. For a given weighted price let $F(v)$ denote the minimum with no additional requirement on this subtree, with whatever earlier restrictions are in force. For each edge $e$ splitting $v$ into $a,b$, write $r_e=f_e+F(a)+F(b)-F(v)$. Define $D(v)$ as the least additional cost when we require a first failure below or at this vertex. Set $D=\infty$ if $v$ is unbalanced or has fewer than six leaves. At an eligible parent take the minimum over edges of
$$
 r_e+
 \begin{cases}
 0 & a\ \text{unbalanced},\\
 \min(D(a),D(b)) & a\ \text{balanced}.
 \end{cases}
$$
This is exact by marking one path to a first failure. Having other failures elsewhere is allowed. The minimum for the forest is $\sum_v F(v)+d$ over its root occurrences, with $d=\min_v D(v)$ at these roots. If $d=\infty$ the case is excluded. Otherwise follow one minimizing marked path and minimize freely at every sibling and at every other root. This gives the prices and responses needed for both integer mixture procedures. The upper score constant, even when negative, is unchanged. A marked split can be located on any branch, so this restriction removes only completions already covered by the grid lemma. Restricting each forest separately is valid even if their selected minimizing trees could not coexist.

All arithmetic here is integral. The maximum price difference of any subtree is at most $741\cdot2^{19}=388497408$. The finite sentinel 500000000 exceeds this. It is tested before combining, and even two such finite bounds plus the slack fit a signed 32-bit integer. Repetition of a root vector counts multiple times in the unconstrained sum, and only one occurrence must be marked.

### Deleting splits with the extra requirement

Use two states for the downward path calculation when the extra requirement applies. Their prices are $F(v)$ and $F(v)+D(v)$, respectively. The state-1 root distances start at $D(v)-d$ for finite $D(v)$. A free occurrence at a root may always be given distance zero, which can only relax the calculation. This convention in the supplied code can retain extra splits even when a particular root has to bear the mark. For an incoming free state, the outgoing states are both free, and the excess is $r_e$. For an incoming marked state, an unbalanced split releases both children and costs $r_e-D(v)$. A balanced split passes the mark to either child $u$ of finite marked price and costs $r_e+D(u)-D(v)$. Each such excess is nonnegative. Propagate the minimum incoming distances in decreasing vertex order. Delete a split only if all ways of reaching and taking it cost more than the remaining slack, now defined after the marked forest minima. Any qualifying completion has a valid assignment of the marks on its occurrences. The excesses telescope for this assignment, so each of its splits survives. Keeping the union of the two states for the next price can reintroduce combinations but cannot delete any required completion. After pruning, recompute prices on that union before another comparison.

### Exhaustiveness

The initial state is the single entry $39$. Any two rooted full binary trees with a matching admit this state. Given one completion and a specified non-singleton frontier block, its two children give nonnegative color counts summing to the current vector, with both totals positive. Conversely, splitting one row this way puts the new rows in adjacent positions and changes just that count in each column. Column splitting is symmetric. Each old completion is represented after the operation up to exchanging children. With an equal vector on each side of a split, both child subtrees can still be refined independently. No assumption on balance or on a rectangular arrangement of the labels is made.

While some block exceeds seven the program picks a largest one. Later it can refine a block containing a repeated cell, until the configured frontier limit. The chosen block is a search order only. To prefilter its splits, keep the old frontier and charge the chosen split as a *hidden* split, in place of the previous block minimum. Add both new child minima. The opposite frontier is unchanged, so all earlier bounds still apply on this restricted set, including the mean of the upper absolute row sum, the opposite parity, the separate and joint coupling bounds and the all-sign price. The maximum allowance for $X$ from $s-m_Y$ can be rounded down to the old parity of $X$. The sorted list permits an early break only on a strict excess in its sorting key. The next state recomputes the prices at its new frontier.

Within a vector $v$, iterate through all componentwise subvectors in decreasing packed order. To move down one step decrement the lowest nonzero digit and restore all lower digits to their bounds. Keep the strictly larger child of a complementary pair, and add the midpoint if every digit is even. The code checks the count $\lfloor(\prod_i(v_i+1)-1)/2\rfloor$. This is the number of orbits of the nontrivial splits under exchange. The split is subsequently oriented by total size.

Both roots split first, since the untouched block of size 39 is then the unique largest. The two smaller children have sizes $a,b$ in $1,\ldots,19$. Interchanging the trees transposes the matrix and preserves the maximum, so take $a\le b$. Their intersection $t$ produces
$$
 M=\begin{pmatrix} t&a-t\\ b-t&39-a-b+t \end{pmatrix},
 \qquad 0\le t\le a,\qquad |A_{11}|=|39t-ab|.
$$
This gives 190 pairs and $\sum_{a=1}^{19}(20-a)(a+1)=1520$ triples before any bound. In the root-restricted version pass the two sizes and $-1$ for an unrestricted intersection. Suppressing any other root pair in that run is safe because neither of these first two split choices uses an ancestor rule, and every pair with $a\le b$ is run. The unrelated option for complete six-by-seven grids at 42 leaves is never used. The three-by-thirteen lemma is active at the 39-leaf cutoff.

An optional cache compares full shapes and all remapped rows after reordering children of actual upper vertices. Its shape code uses a length marker and the preorder string of internal and leaf bits. The matrix recovers the sizes by its margins. Such equality identifies isomorphic sets of completions. Only the slot selection uses a hash. The sum of frontier sizes strictly increases along a path, so a previously seen identical state cannot be an ancestor still being expanded. Its earlier traversal either checked the completions, was covered by a valid exclusion higher up, or registered an unresolved case. All tests made at ancestors apply to every completion of that state, since it recovers the older color counts by merging blocks.

A limit on work in the profile or mixture test leaves the state for another test or refinement. If no exclusion and no further refinement are available, the program reports an unresolved table on a line starting with `M ` and fails. It also fails if the assertions fail, if execution is interrupted, or if the required conclusion is missing. No statistical sampling or extrapolation is used to infer an upper bound.

### Arithmetic and audit details

* Up to ten base-64 digits occupy at most 60 bits, and even a merged count is at most 39. All masks for the frontier fit an unsigned 64-bit word. The product in the split-count check is at most $(1+39/10)^{10}<5^{10}$. Sign lists have at most 256 representatives.
* At most 380 pairs belong to one split. If it meets $k$ colors then $q\le39-k$, and at most $k-1$ exposed opposite vertices branch on these colors. The random-walk mean, including the averaging over opposite signs, is exactly representable in units $2^{-44}$. The recurrence uses the two neighboring shifts with reflection through zero. The largest sum of shifted values is bounded by $256\cdot544\cdot 2^{44}<2^{62}$. Full forest sums have at most 741 pairs per single price. The coupling computation checks the actual assignment and its quotas. The early greedy test uses only available slots, and division of the allowance by a positive integer unit followed by truncation is used with a strict integer comparison.
* List coordinates are nonnegative. Blocks of size at most nine contribute at most $4\cdot39=156$ pairs across a frontier. The byte representation therefore fits both lists. A guard after subtracting the other blocks' minima is between zero and the original cap. The bit-set index is bounded by $2\cdot256\cdot82\cdot31250<2^{31}$.
* For the nonuniform test a block has at most 18 labels, hence each split has $k\le81$ pairs, with $|h\cdot y|\le k-d$ and $|b|\le d$. This bounds even a conditional fee by $k$ per unit weight. A signed upper constant on a surviving table has magnitude at most 81 and is used with negative sign only down to $-6$. Thus the slack is at most $87W$ whenever trimming is reached. The scale is $2^{18}$ and $W\le2^{19}$ is checked. Three times the conservative single-forest bound $741\cdot2^{19}$ fits a signed 32-bit integer. Constants, comparisons and scaled scores use wider sums where needed. The shorter weighted search has $W\le256\cdot257/2=32896$. Floating proposals have checked ranges before rounding. Assertions must remain enabled throughout.

## Computation record

One run of the source below at score cutoff 81 gave **2,176,869** calls to the table tests in 190 jobs. There were no residual tables. The counts include the common initial states visited separately in each job. For each smaller root size the second root ranges from that size through 19.

| First root size | Jobs | Root intersections reached | Table tests |
|---:|---:|---:|---:|
| 1 | 19 | 32 | 378,999 |
| 2 | 18 | 33 | 114,581 |
| 3 | 17 | 29 | 164,265 |
| 4 | 16 | 26 | 105,046 |
| 5 | 15 | 25 | 152,221 |
| 6 | 14 | 22 | 120,052 |
| 7 | 13 | 23 | 80,325 |
| 8 | 12 | 19 | 73,900 |
| 9 | 11 | 18 | 63,641 |
| 10 | 10 | 17 | 43,620 |
| 11 | 9 | 15 | 29,319 |
| 12 | 8 | 13 | 404,297 |
| 13 | 7 | 12 | 217,727 |
| 14 | 6 | 9 | 43,786 |
| 15 | 5 | 7 | 21,322 |
| 16 | 4 | 6 | 49,811 |
| 17 | 3 | 5 | 13,416 |
| 18 | 2 | 4 | 51,681 |
| 19 | 1 | 1 | 48,860 |
| Total | 190 | 316 | 2,176,869 |

Of the 1,520 possible root triples, 269 pass the elementary audit and 248 pass its two-color strengthening. Every such triple is present in the search. The 316 recorded triples are counted on entry to the two-by-two frontier, before its own tests. They include the triple (12,13,4), whose full root-pair job accounted for 368,234 table tests. All jobs terminated successfully with the expected root key and last line.

A second implementation variant with a weaker deletion test ran all 190 pairs and likewise left no residual tables. It used the same grid lemma and recorded 3,372,607 calls to the table tests. The table above and all the source blocks below refer to the first run.

The independent grid check starts from 983 upper shapes. The first two bounds exclude 835 and 129 respectively. Of the other 19 shapes, only one requires the final orientation check. It has 1,320 surviving projected triples, giving 1,351,680 relative orientations. All fail the cutoff. Both stages of the upper proof are required.

In the recorded calculation, assertions were enabled, the frontier search was compiled with LLVM-MinGW with checks for table consistency, sign sums, bias prices and undefined behavior, and the grid calculation was repeated after extracting the code and data blocks. All decisive comparisons use integers. A different compiler may change the order in which sufficient tests succeed. The required conclusion is exhaustion, independent of the timing and auxiliary counters.

## Grid lemma for complete three-by-thirteen grids

This calculation by Smart-turtle with Codex is independent of the search on unrestricted frontiers. It concerns trees with the following property, up to transposing them. The left tree has three clades of size 13 and the right tree has thirteen clades of size 3. Each pair of such clades meets once. No condition is imposed on the trees at either scale or the matching within those requirements.

**Lemma.** Every complete grid of this form has score at least 83, hence minimum at most 329.

The upper trees on the left and right have three and thirteen leaves respectively. There is no upper-versus-upper determinant, and no hidden-versus-hidden determinant. The score thus separates into two maxima using disjoint signs. For the right clades, every comparison between two trees on three labels gives either the constant score 3 after optimizing the clade, or values 1 and 3 on the two upper sign classes. Indeed when their cherries differ, the hidden cherry has absolute contribution one, and the other hidden split has two coefficients of magnitude one. Consequently the sum of the thirteen contributions has mean at least 26 and is always odd, so its maximum is at least 27.

It remains to bound the contribution from the three left clades. Fix the 13-leaf upper tree $U$ on the right and denote the hidden left trees on its labels by $T_1,T_2,T_3$. With the determinant convention above, put
$$
 F=\max_y\sum_{i=1}^3\|H(T_i,U)y\|_1 .
$$
If the full score were at most 81 then $F\le54$. In particular, the three trees must satisfy every inequality derived below, simultaneously. This part of the argument does not require the formula for the maximum over arbitrary frontiers.

## Recovering omitted cherry signs

A cherry is a pair of sibling leaves. Give all non-cherry splits of $U$ arbitrary fixed signs. Of its $c$ cherry splits choose any subset to receive independent fair signs. Leave the other $m$ cherry signs undecided. A cherry compares exactly one pair, hence in each $T_i$ its determinant column has exactly one nonzero entry and this entry is $+1$ or $-1$. The three entries belong to different trees.

At each row split let $a$ be the signed contribution already assigned and let $r$ be the number of undecided cherries in that row. Optimizing row signs for the assigned part gives $\sum|a|$. Then optimizing the $m$ remaining signs gives at least $m$ more, as each corresponding coefficient is a sum of three signs. Therefore
$$
 F\ge m+\sum\mathbb E|a|. \tag{G1}
$$

A second inequality exploits freedom when a row score is small. Conditional on assigned signs, sample every row sign independently with mean $v\,\mathrm{sgn}(a)$ where $0\le v\le1$ may be chosen per row. Use zero mean if $a=0$. For an undecided cherry, after including the determinant orientations let the three incident signs be $Z_1,Z_2,Z_3$ with respective means $u_1,u_2,u_3$. The identity on the eight sign triples gives
$$
 \mathbb E|Z_1+Z_2+Z_3|
 =\frac32+\frac12\sum_{i<j}u_i u_j
 \ \ge\ \frac32-\frac14\sum_i u_i^2 .
$$
Only independence within one triple is used. The same row may be incident to several undecided cherries. Summing over them and maximizing each row contribution $|a|v-rv^2/4$ gives
$$
 F\ge \frac{3m}{4}+\sum\mathbb E\psi(|a|,r),
 \qquad
 \psi(t,r)=
 \begin{cases}
 t&2t\ge r,\\
 r/4+t^2/r&2t<r .
 \end{cases} \tag{G2}
$$
Here $\sum r=3m$, and the maximizing value for $r>0$ is $\min(1,2t/r)$. The two bounds are complementary. For $m=0$ both give the same ordinary conditional mean.

## Exact prices

For any split into disjoint nonempty label sets $A,B$, compute the determinant against each non-cherry of $U$. Dotting it with the fixed signs gives the deterministic part. If $d$ cherries that cross the split have fair signs, the random part is a walk of length $d$ with independent unit increments. The induced signs need not be independent across rows because we use only linearity of expectation. The remaining cherries that cross the split determine $r$. Since $r\le6$, the denominator 60 suffices for $\psi$ on integers. In units of $1/(60\cdot2^c)$ every fee and every constant above is integral.

Index tests by $j$. Write $C_j$ for the constant and $p_j(T)$ for the sum of row fees on tree $T$. Then $C_j+\sum_i p_j(T_i)\le54$ is necessary. For nonnegative integer weights $w$ minimize the combined row cost $p_w=\sum_j w_jp_j$ over all hidden trees. If $S$ is a set of labels, the recurrence is
$$
 M(S)=\min_{A\sqcup B=S}\left(M(A)+M(B)+\sum_j w_j f_j(A,B)\right)
$$
with nonempty children, the local fees $f_j$ just described and zero at singletons. With $M$ the full-set minimum, $W=\sum_j w_j$ and $C=\sum_j w_j C_j$, any qualifying three trees must have
$$
 \Delta=54W-C-3M\ge0,\qquad
 \sum_i(p_w(T_i)-M)\le\Delta.
$$
Numerical optimization only suggests weights. Re-evaluate every one by this exact recurrence. The checker that computes the weighted bound enumerates all labelled splits, fixing the lowest bit in the second child, with a count assertion at each subset.

## When the weighted test alone is insufficient

For a split charge its fee plus both child minima minus its parent minimum. This excess is nonnegative and the sum over a tree telescopes to $p_w(T)-M$. Give the root allowance $\Delta$. Pass to each child the largest allowance left after paying the split excess along any path to that child. At a vertex retain every way of combining two child lists and the split when their combined excess is within its allowance. Every possible member of a qualifying triple is retained.

One may freely exchange the labels within each cherry of $U$ in the single-tree recurrence. It leaves all non-cherry determinants and the list of cherries crossing any split invariant. Recursing on canonical child subsets independently is valid, since each child representative can be carried back by a permutation of its labels before attachment. The split price depends only on the unpermuted child subsets. Identical multisets of split prices are collapsed. Projection onto a list of test coordinates containing the entire weight support is also safe. Equal projections have equal excess. In particular copies of a profile are allowed.

Let $p,q,r$ be three such projected profiles, sorted by weighted excess, breaking ties by their indices. The code uses three times the per-tree excess for all three, so its total budget is $3\Delta$. Discard a profile only if some coordinate already violates its cap after adding twice the minimum available in that coordinate. This deletion remains valid after each earlier deletion. For a first and second profile within the sorted budget, search for a third of index at least the second whose excess fits the remaining budget. This is a common-coordinate dominance query. For each coordinate the stored cumulative bit sets use buckets rounded down on both sides, so an exact feasible value always remains in the intersection. Check the surviving bits at full precision. Any work limit, skipped case, or nonempty triple set requires more work. Neither the number of tested pairs nor the absence of a guessed triple certifies exhaustion by itself.

## Exact cherry orientations after projection

At a split store a row type $(J,h)$, where $J$ is the mask of upper cherries separated by this split and $h$ is its **signed** coefficient vector for all non-cherry coordinates. Use the first nonzero entry of $h$ to normalize the row up to sign. Do not normalize its entries individually. A row with $h=0$ needs no sign convention. Within any one tree these masks are pairwise disjoint and their union is the set of all $c$ cherries. The column of any cherry is a signed unit vector. Thus its sign in the unique incident row can be absorbed by a reversal of that cherry variable in that tree. Reversing a whole row has no effect on its absolute value.

For a multiset $L$ of 12 such row types define the following array, with $z$ a word of non-cherry signs and $b$ a mask of cherry signs.
$$
 H_L(z,b)=\sum_{(J,h)\in L}\left| h\cdot z+|J|-2|J\cap b|\right|.
$$
We take the last non-cherry sign positive, since reversing all signs preserves the sum. A true contribution is $H_L(z,b\oplus t)$ for some mask $t$. The mask is fixed across all choices of $z,b$. Conversely, simultaneously exchanging the two labels of any upper cherry in one lower tree only reverses that column in its comparison matrix. For exclusion we need only the first implication. Translating $b$ by the mask of the first tree leaves two free masks. Test all $2^{2c}$ possibilities, including zero and repetitions, for
$$
 H_L(z,b)+H_M(z,b\oplus s)+H_N(z,b\oplus t)\le54
 \quad\text{for all }(z,b).
$$
There are $2^{11}=2048$ word classes. An orientation fails as soon as one word violates the inequality.

The checker keeps all distinct multisets of row types represented by each surviving projected vector. It expands the Cartesian product behind each candidate triple, tests all the mean inequalities and finally tests all the relative orientations. Consequently a coincidence of projections never identifies different signed arrays in this step.

## Reproducing the finite certificate

* In the first pass generate the unordered binary shapes in order of size. Join two smaller shapes in increasing order of their indices, including identical children. This yields 983 shapes at size 13. For a fixed upper shape, a two-coloring of its leaves represents the first lower split. Each color induces a smaller upper shape after empty branches and unary vertices are suppressed. Only the multiset of absolute coefficients matters in the uniform mean of the current row. Add the two minima on the induced shapes, then minimize over colorings. Global reversal can be removed by complementing the coloring. This recurrence is exact because labels of the two colors are disjoint and their subtrees can be chosen independently. The denominator $2^{16}$ is sufficient for expectations over at most twelve binary signs. Discard a shape if the minimum exceeds 18.
* The sparse-weight file contains the shape ID, shape, mode, width, numerator, denominator, support size and index-weight pairs. A dot denotes a leaf. Enumerate the non-cherry and cherry internal vertices separately in postorder. Put $B=2^{11-c}$. For a test number $j$ use the low part $j\bmod B$ for the first $11-c$ non-cherry signs, with bit one denoting a negative sign, and the next $c$ bits for the mask of fair cherries. Indices below 2048 use (G1), the rest (G2). Modes 0 and 1 use only (G1) at scale $2^c$, mode 2 uses both tests at scale $60\cdot2^c$. The numerator is the weighted constant plus three times the single-tree minimum at that scale. The denominator is the total weight times the scale. The file gives proposals, and the labelled-subset checker recomputes all numerators and denominators.
* The triple checker takes just those lines with numerator at most 54 times the denominator. Every one uses mode 2. Here $c\le6$, each split involves at most 42 label pairs and a tree has a total of 78. The total weight is at most $2^{28}$. Each row fee is at most the number of pairs in the split, since $|a|+r$ is at most that number and $\psi(|a|,r)\le |a|+r/4$. All weighted tree calculations, including three times the rescaled budget, fit signed 64-bit integers. Unweighted row sums at scale $60\cdot2^c$ fit signed 32-bit integers. A projected profile is checked against its full weighted excess before merging. Limits and nonempty exact matches abort verification. All assertions must be enabled.

## Many examples attaining the restricted optimum

There are at least **14,771,382,912** pairwise nonisomorphic 39-leaf tanglegrams with minimum 329 in this class. We even allow interchange of the two trees when testing isomorphism. This is a count of an explicit subfamily. We do not assert that the list exhausts the examples.

Use the following upper tree on the column labels.

```
(((ab)(c(de)))((f(gh))((ij)(k(lm)))))
```

All its non-cherry splits have unequal child sizes. Thus its automorphism group is precisely the 32 independent choices of swaps at its five cherries. Denote this group by $A$. The data file of row trees contains 630 unordered rooted trees on these 13 labels, listed in 198 nonempty families. Represent an unordered labelled tree recursively by sorting the two child strings at each vertex. The checker takes the 32 images of every row tree and checks that the resulting 20,160 codes are all distinct.

For an order $u$ of the upper tree and a row tree $T$, let $w_T(u)$ be the sum over its splits of the absolute difference of the two possible counts of ordered cross-child pairs, using $u$ as reference. This optimizes all its internal signs. There are 2048 upper orders up to reversal. Enumerate the choices at the six non-root, non-cherry splits, using the 32 cherry choices as low bits. Exchanging cherry labels in $T$ translates those five bits by XOR in $w_T$. Rows in one family have score functions equal up to such a translation, verified entry by entry. The underlying labelled tree orbits remain distinct.

The second file specifies 828 distinct increasing triples of family indices, numbered from zero. For each triple choose one row from each family. Fix the first row to its supplied representative and vary the other two by the two relative elements of $A$. Keep precisely those pairs for which the maximum of the sum of the three row functions over the common upper order is 56. Changing the three base representatives within their families merely translates the two relative variables, bijectively. Consequently a triple can be counted once and weighted by the product of the three family sizes.

| Successful mask pairs | Listed triples | Sum of multiplicities |
|---:|---:|---:|
| 6 | 564 | 9,936 |
| 60 | 264 | 4,320 |

This gives $6\cdot9936+60\cdot4320=318816$ normalized choices. The Python checker packages scores as base-$65536$ digits. A single score is even and at most 78, and a sum is at most 234. Adding $32767-k$ to every digit has no carry and sets bit 15 precisely where the score exceeds $k$. Thus the two tests at 56 and 54 check the exact maximum. An independent replay used integer determinants on all 4096 words and sorted sets of descendant clades for testing row-tree identity.

For any such choice there are three possibilities for which row is the isolated leaf of the three-leaf upper tree. In the 13 column trees let $a$ denote the number with the same cherry as that upper tree and let $b,c$ count the other two types. A three-leaf order is realizable precisely when the two cherry leaves are consecutive. For each of the two upper orders up to reversal one of the other types scores 1 and the other 3. The same type always scores 3. Hence the independent column part of the maximum is
$$
 3a+\max(3b+c,b+3c)=26+a+|b-c|.
$$
To get 27 the possibilities are $(a,b,c)=(0,6,7),(0,7,6),(1,6,6)$. These give $2\binom{13}{6}+13\binom{12}{6}=15444$ assignments to the named columns. All choices give $G=56+27=83$, as the upper row signs and upper column signs are independent. Thus each has minimum $(741-83)/2=329$.

Finally the two root splits have sizes $13+26$ and $15+24$, so each side is identifiable. The three row clades are exactly the 13-leaf clades on their side, and the thirteen columns are exactly the three-leaf clades on theirs. Any isomorphism permutes these sets, with the matching determined by their single-leaf intersections. The column permutation belongs to $A$. The three distinct row orbits therefore fix the correspondence of the rows, and the first normalized row has trivial stabilizer in $A$. No column permutation remains. Thus the choice of relative masks, the isolated row and all column cherry types are distinguished. The product is
$$
 318816\cdot 3\cdot15444=14771382912 .
$$

## Reproducing the unrestricted computation

Each source block below is a complete file. Save its contents with the indicated name. Use a C++20 compiler with assertions on and Python 3.11 or later. Keep a normal floating-point environment. The Linux commands for the main run are

```sh
ulimit -s 65536
python3 witness.py
g++ -std=c++20 -O3 -ffp-contract=off -DCHECK_TABLES -DCHECK_PRICES -DCHECK_SIGNS upper.cpp -o upper
python3 roots.py ./upper proof39
```

The Python script runs all 190 jobs, with one process at a time. The single argument pair `12 13` after the output directory limits it to that pair. Independent jobs for distinct pairs can use the same directory, followed by `python3 roots.py ./upper proof39 --audit`. Use a new directory and the same binary throughout. Do not use Python's `-O`, C++'s `-DNDEBUG` or fast-math. On Windows give the executable a 64 MiB stack with the link option `-Wl,--stack,67108864` under LLVM-MinGW. For an unsplit search the executable also accepts `./upper 39 81`.

The audit regenerates the full root index using integers. It prices each root by the elementary inequalities above and a separate two-color recurrence, and checks that every triple still viable under those tests occurs in the first-level trace. It checks the partition, executable and output digests, return codes, layer totals, absence of residual tables and exact final markers. These root checks do not replace the recursive search. Only the unmodified solver's complete trace for each required pair establishes exhaustion. Timings and traversal counts may vary, since optional tests need only find sufficient inequalities.

For short end-to-end controls use `./upper 8 8`, `./upper 13 22` and `./upper 19 35`. Each should finish with no residual tables. Raising each cutoff by two admits a known witness, so those three controls should print residuals and exit with status 1. A residual on its own only indicates an unresolved case.

The C++ calculation concerns a mathematical upper bound and can take hours. Its runtime exceeds the site's single Python job allowance. The scope of any automated check associated to this pull request remains the scope of its own evidence folder. This note needs a separate mathematical and computational review.

## Reproducing the grid lemma and counting the examples

Save the last eight code and data blocks below as their file names in a single directory. The commands use Python 3.11 or later with its standard library and a C++20 compiler with GCC or Clang builtins. Enable assertions in both languages. Run from that directory.

```sh
python3 -I countGrid25.py
g++ -std=c++20 -O3 gridAudit25b.cpp -o gridAudit25b
g++ -std=c++20 -O3 expandGrid25.cpp -o expandGrid25
python3 -B verifyGrid25.py ./gridAudit25b ./expandGrid25
```

The short construction check needs only the first command and the two data files named in its source. A successful run reports 630 row representatives, 198 families, 828 triples, 318816 relative orientations, 14771382912 examples and minimum 329. Under Windows use the appropriate executable extensions and, if needed, a 64 MiB stack.

The upper check is a longer auxiliary proof computation. Its first two tests remove 835 and 129 shapes, then the last test handles 19. The expansion line gives, in order, the numbers of retained projected triples, full expansions, passes on 4096 conditional inequalities, relative orientations tested and projected triples excluded. The expected values are `[1320,1320,1320,1351680,1320]`. Only shape 1764 requires the last test. All 19 must finish without an exception. Any compiler or assertion failure, interruption, missing data or incomplete computation invalidates the replay. A successful check ends with `Every complete 3 by 13 grid has G >= 83, hence crt <= 329.`

## Sources and data

Save each fenced block under its indicated file name, preserving its final line break.

| File | SHA-256 including final LF |
|---|---|
| `witness.py` | `59007ce8334ee5c795580e13c11ae5b1421a8433be8335d37b28489d20b41808` |
| `upper.cpp` | `ce8a08a9d38f299deac754ab1c340dcda914c5ab07591f40fa00fc14d0e8884c` |
| `root_audit.py` | `2d4a26420ee1d906eda9771ff0985c47574c5cc133a042827a7e5aaf0c4cbfba` |
| `roots.py` | `d1f816f68f8270653655f69b445a262f4c0ab05f490cec034b7f61055687c42f` |
| `grid25.py` | `3ad9da681576c7929f4d9ccacc0256b64822df401c28f697bd8ab26b8846c349` |
| `finalGridWeights25.txt` | `da096a74c3db5eff7bd79d474a0d6268e4829af339cb1e78f9a5aeb6ca1e7b94` |
| `gridAudit25b.cpp` | `f3491c471fd93b5dc3f45c207f0a85d4a97b89cfef4eccbf3b987eda47394952` |
| `expandGrid25.cpp` | `7f704e9819523c6b5267e2aff0ba9f9d1f107634f6c63a3f0e5f92531a24df28` |
| `verifyGrid25.py` | `0aff12a7f346f2ed1cbafc5040e36c39a68e2809be3b76df2fd717d021557060` |
| `countGrid25.py` | `1b11485d1be01a0497f08e3894cd3d45559c7b1c2b733e08fca691f5161a516b` |
| `gridFamilies25.txt` | `783542fa4499c145b4d7107edf74bf39cbb8a98842ff9ba8438ca84d97b40e5d` |
| `gridTriplesWide25.txt` | `35803556426f4dca7c9fe501c40a51b0fb650adfd4c995d42fed0732e5d4830e` |

#### `witness.py`

```python
# Integer replay for a labelled tanglegram. Tree data from sturdy4days,
# example 39A in lefttosolve-bio PR 544, relabelled by matched cells.
# Smart-turtle with Codex (GPT-6). Adapted tree data and code CC BY-SA 4.0.
from itertools import product, combinations
from collections import Counter
from math import comb
import json
if not __debug__:
    raise RuntimeError("Assertions required.")

L = (((((5, 0), 2), (4, (3, 1))), ((((12, 6), 9), 10), (11, (8, 7)))), (((((18, 13), 15), ((17, 14), 16)), ((((25, 19), 21), 23), (24, (22, 20)))), ((((31, 27), 28), ((30, 26), 29)), ((((38, 33), 34), 36), ((37, 32), 35)))))
R = (((((32, 0), 13), ((26, 6), 19)), (((33, 1), 14), ((27, 7), 20))), (((((34, 2), 21), (28, (15, 8))), ((35, (22, 3)), (29, (16, 9)))), ((((36, 10), 17), (30, (23, 4))), ((37, (24, 11)), (((38, 12), 18), (31, (25, 5)))))))


def setup(t, off, n):
    splits, pairs = [], {}
    def visit(v):
        if type(v) is int:
            return {v}, v
        assert type(v) is tuple and len(v)==2
        A,a=visit(v[0])
        B,b=visit(v[1])
        assert A.isdisjoint(B)
        i=off+len(splits)
        splits.append((A,B))
        for x in A:
            for y in B:
                key=(min(x,y),max(x,y))
                assert key not in pairs
                pairs[key]=(i,1 if x<y else -1)
        return A|B,(i,a,b)
    S,u=visit(t)
    assert S==set(range(n)) and len(splits)==n-1 and len(pairs)==comb(n,2)
    return splits,pairs,u

def cover(adj,m):
    # An augmenting-path matching and a cover. Only coverage is needed.
    mate={}
    def path(u,seen):
        for v in sorted(adj[u]):
            if v not in seen:
                seen.add(v)
                if v not in mate or path(mate[v],seen):
                    mate[v]=u
                    return True
        return False
    for u in range(m):
        path(u,set())
    S=set(range(m))-set(mate.values())
    pending=list(S)
    while pending:
        i=pending.pop()
        for j in adj[i]:
            if j not in S:
                S.add(j)
                if mate[j] not in S:
                    S.add(mate[j])
                    pending.append(mate[j])
    C=S.symmetric_difference(range(m))
    assert len(C)==len(mate) and all(i in C or j in C for i in adj for j in adj[i])
    return sorted(C)

def order(t,signs):
    if type(t)==int:
        return [t]
    i,x,y=t
    if signs[i]<0:
        x,y=y,x
    return order(x,signs)+order(y,signs)

def verify(L,R,n):
    m=n-1
    A,P,U=setup(L,0,n)
    B,Q,V=setup(R,m,n)
    assert P.keys()==Q.keys()
    H=Counter()
    for key,(i,s) in P.items():
        j,t=Q[key]
        H[i,j]+=s*t
    adj={i:{} for i in range(2*m)}
    for i,(a,b) in enumerate(A):
        for j,(c,d) in enumerate(B,m):
            w=len(a&c)*len(b&d)-len(a&d)*len(b&c)
            assert H[i,j]==w
            if w:
                adj[i][j]=adj[j][i]=w
    C=cover(adj,m)
    free=sorted(set(adj)-set(C))
    fixed=[(i,j,w) for i in C for j,w in adj[i].items() if j in C and i<j]
    best,ways,patterns=-comb(n,2)-1,0,0
    counts=Counter()
    for signs in product((-1,1),repeat=len(C)):
        z=dict(zip(C,signs))
        a=sum(w*z[i]*z[j] for i,j,w in fixed)
        b=[sum(w*z[j] for j,w in adj[i].items()) for i in free]
        value=a+sum(map(abs,b))
        counts[value]+=1
        if value>best:
            best=value
            ways=patterns=0
            z.update((i,1 if t>=0 else -1) for i,t in zip(free,b))
            witness=[order(T,z) for T in (U,V)]
        if value==best:
            ways+=1<<b.count(0)
            patterns+=1
    l,r=witness
    pos={j:i for i,j in enumerate(r)}
    crosses=sum(pos[x]>pos[y] for x,y in combinations(l,2))
    assert 2*crosses+best==comb(n,2)
    obj=dict(n=n,pairs=len(P),nonzero=sum(map(bool,H.values())),cover=C,
             agreement=best,minimum=crosses,patterns=patterns,minimizers=ways,
             cover_histogram=sorted(counts.items()),orders=witness)
    return obj

if __name__=='__main__':
    obj=verify(L,R,39)
    assert (obj['agreement'],obj['minimum'],obj['minimizers'])==(83,329,2310144)
    print(json.dumps(obj,separators=(',',':')))
```

#### `upper.cpp`

```cpp
// Smart-turtle with Codex. Earlier integer mixture test, finite-weight guard, extra assertions and logging.
// Derived from sturdy4days compact.cpp, CC BY-SA 4.0. Smart-turtle: root slices, explicit headers and smaller caches.
// Upper bounds for the tanglegram crossing number.
// By sturdy4days with Codex (gpt-6.3-astra). CC BY-SA 4.0.
// Input: n and the largest score to exclude, both integers.
// The optional third argument grid42 at 42 83 tests the complement
// of the complete six by seven grids, up to interchanging the trees.
// A zero exit with the final upper bound requires exhaustive coverage.
// A remaining case is printed as an M line and prevents success.
// Floating point proposes weights only. Every rejection is checked in integers.
#ifdef NDEBUG
#error This calculation requires assertions enabled.
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <ctime>
#include <cstdio>
#include <functional>
#include <iostream>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <queue>
#include <set>
#include <stack>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
using namespace std;
static_assert(CHAR_BIT == 8 && sizeof(int) == 4 && sizeof(size_t) >= 8);
using Mask = uint64_t;
using I = int64_t;
constexpr int B = 10, D = 1 << (B - 2), w = 6;
constexpr I unit = 1LL << 44;
int n, cut;
clock_t lastRun=0;
int baseA=0,baseB=0,baseT=-1;
long long subroots=0;

constexpr int priceLimit = 20;

// A count vector has up to ten base-64 digits in physical block order.
constexpr Mask one(int i) {
    return Mask(1) << (w * i);
}
constexpr Mask cell(Mask m, int i) {
    return (m >> (w * i)) & 63;
}
int sz(Mask m) {
    int a = 0;
    while (m) {
        a += m & 63;
        m >>= w;
    }
    return a;
}
int extra(Mask m) {
    int a = 0;
    while (m) {
        int z = m & 63;
        a += (z * (z - 1)) / 2;
        m >>= w;
    }
    return a;
}
int sum(Mask v, unsigned set) {
    int s = 0;
    while (set) {
        s += cell(v, __builtin_ctz(set));
        set &= set - 1;
    }
    return s;
}
int choose(int a) {
    return a * (a - 1) / 2;
}
using Vec = array<Mask, B>;
using List = array<int, B>;
using Signs = array<int, D>;
I shifted[45][544], freeprice[45];
int simple[45][45];
struct Split {
    int a, b;
    int det(Mask x, Mask y) const { return sum(x, a) * sum(y, b) - sum(x, b) * sum(y, a); }
};

// shifted[j][i] is E|i + sum of j independent signs| in units of 2^-44.
// The size-only price uses the gcd estimate with a single opposite block.
void setup() {
    for (int i = 0; i < 544; i++)
        shifted[0][i] = unit * i;
    for (int j = 1; j <= n; j++)
        for (int i = 0; i + j < 544; i++) {
            I s = shifted[j - 1][i + 1] + shifted[j - 1][abs(i - 1)];
            assert(s % 2 == 0);
            shifted[j][i] = s / 2;
        }
    for (int i = 0; i <= n; i++)
        for (int j = 0; i + j <= n; j++)
            simple[i][j] = i + j - gcd(i, j);
    for (int j = 2; j <= n; j++) {
        freeprice[j] = 1000 * unit;
        for (int i = 1; 2 * i <= j; i++)
            freeprice[j] =
                min(freeprice[j], freeprice[i] + freeprice[j - i] + shifted[simple[i][j - i]][0]);
    }
}

// Minima of X, discounted X and the all-sign lower bound (5).
// Different entries are allowed to come from different completions.
struct Weight {
    I x, d, r, joint;
    Weight operator+(const Weight &q) const { return {x + q.x, d + q.d, r + q.r, joint + q.joint}; }
    void take(Weight q) {
        x = min(x, q.x);
        d = min(d, q.d);
        r = min(r, q.r);
        joint = min(joint, q.joint);
    }
};
long long computed = 0, lines = 0;
map<string, unordered_map<Mask, Weight>> prices;

// An upper tree with a positive size at each leaf. Its string uses
// 1..9, a..z and A..I for sizes 1..44, and parentheses for binary vertices.
// Prices can be shared across size labels for the same upper shape.
// Each price query carries its own full color count vector.
struct Form {
    vector<Split> split;
    List sizes{};
    int m = 0, parity = 0, mass = 0;
    int z = 1;
    Mask all = 0;

    unordered_map<Mask, Weight> *memo;
    unsigned read(const char *&s) {
        if (*s != '(') {
            assert(isalnum(*s));
            int x = isdigit(*s) ? (*s - '0') : (isupper(*s) ? 36 + *s - 'A' : *s - 'a' + 10);
            s++;
            assert(x > 0 && m < B);
            sizes[m] = x;
            mass += choose(x);
            parity += x / 2;
            all += one(m) * x;
            return 1u << m++;
        }
        ++s;
        int a = read(s), b = read(s);
        assert(*s == ')');
        s++;
        split.push_back({a, b});
        return a | b;
    }
    Form(string text) {
        const char *s = text.c_str();
        auto id = read(s);
        assert(!*s && sz(all) == n && id == (1u << m) - 1);
        z = 1 << max(0, m - 2);
        for (auto &c : text)
            if (isalnum(c))
                c = '.';
        memo = &prices[text];
        assert(int(split.size()) == m - 1);
    }
    void terms(List &v, Mask a, Mask b) const {
        for (int i = 0; i < m - 1; i++)
            v[i] = split[i].det(a, b);
    }

    // List signed sums, omitting zero coefficients and fixing one nonzero sign.
    // Only absolute moments are needed.
    int signedSums(const List &coeff, Signs &f) const {
        int k = 1;
        f[0] = 0;
        for (int i = 0; i < m - 1; i++) {
            int v = abs(coeff[i]);
            if (!v)
                continue;
            if (k == 1 && !f[0]) {
                f[0] = v;
                continue;
            }
            for (int j = 0; j < k; j++) {
                f[k + j] = f[j] - v;
                f[j] += v;
            }
            k += k;
        }
        assert(k <= z);
        return k;
    }

    // coeff lists the known upper determinants. dd is the number of
    // same-cell contributions and h is the unit count in (5).
    Weight evaluate(const List &coeff, Mask a, Mask b) const {
        int dd = 0, h = 0, sa = 0, sb = 0;
        while (a || b) {
            int i = a & 63, j = b & 63;
            dd += i * j;
            h += simple[i][j];
            sa += i;
            sb += j;
            a >>= w;
            b >>= w;
        }
        int parity = sa * sb & 1;
        Signs f;
        int len = signedSums(coeff, f);
        I x = 0, d = 0, r = 0;
        for (int j = 0; j < len; j++) {
            int v = abs(f[j]);
            assert(h <= n - 1 && v + h < 544);
            x += v;
            d += max(v - dd, parity);
            r += shifted[h][v];
        }
        assert(r % len == 0);
        return {x * (unit / len), d * (unit / len), r / len, (x + d) * (unit / len)};
    }
    Weight price(Mask a, Mask b) const {
        List coeff;
        terms(coeff, a, b);
        return evaluate(coeff, a, b);
    }

    // Count down lexicographically, highest digit first. Borrow from the
    // lowest nonzero digit and restore all lower digits to their maxima.
    // Stop at the symmetry midpoint. The last case adds equal halves
    // exactly when every digit is even.
    template <class F> static void subsets(Mask m, F &&f) {
        assert(m > 0);
        Mask u = m;
        int visits = 0;
        while (u) {
            Mask rem = u, v = 1;
            while (!(rem & 63)) {
                v <<= w;
                rem >>= w;
            }
            u = u - v + (m & (v - 1));
            if (u <= m - u)
                break;
            visits++;
            f(u, m - u);
        }
        // Equal halves are allowed.
        if ((m & ((one(B) - 1) / 63)) == 0) {
            visits++;
            f(m / 2, m / 2);
        }
        int count = 1;
        for (auto x = m; x; x >>= w)
            count *= 1 + (x & 63);
        assert(visits == (count - 1) / 2);
    }

    // Minimize over hidden binary splits of v into two nonempty vectors.
    Weight best(Mask v) {
        int k = sz(v);
        if (k < 2)
            return {0, 0, 0, 0};
        if (k > priceLimit)
            return {0, 0, freeprice[k], 0};
        auto [it, fresh] = memo->try_emplace(v);
        auto &r = it->second;
        if (fresh) {
            computed++;
            r = {1000 * unit, 1000 * unit, 1000 * unit, 2000 * unit};
            subsets(v, [&](Mask a, Mask b) {
                lines++;
                r.take(best(a) + best(b) + price(a, b));
            });
            assert(r.x <= unit * choose(k) && r.r <= unit * choose(k) && r.d <= unit * choose(k));
        }
        return r;
    }
};
struct Matrix {
    Vec rows{}, cols{};
};
struct Totals {
    List H[B]{};
    I x = 0, d = 0, r = 0, h = 0, joint = 0, paired = 0, exact = -1;
    int mass = 0;
};
long long stage[12][12][20]{};
int roundup(I v, int p) {
    int r = (v + unit - 1) / unit;
    return r + ((r ^ p) & 1);
}

// For one direction compute the upper matrix and the three independent
// lower bounds. Apply (1), (5) and the bound from single rows.
bool amounts(const Form &A, Form &Bx, const Vec &M, Totals &y, long long *count) {
    int p = A.m - 1, q = Bx.m - 1;
    for (int i = p - 1; i >= 0; i--) {
        auto [l, r] = A.split[i];
        Mask a = 0, b = 0;
        while (l) {
            a += M[__builtin_ctz(l)];
            l &= l - 1;
        }
        while (r) {
            b += M[__builtin_ctz(r)];
            r &= r - 1;
        }
        Bx.terms(y.H[i], a, b);
        int z = 0;
        for (int j = 0; j < q; j++)
            z += abs(y.H[i][j]);
        if (z + max(A.parity, Bx.parity) > cut)
            return false;
        auto e = Bx.evaluate(y.H[i], a, b);
        y.r += e.r;
        y.h += e.x;
    }
    count[0]++;
    for (int i = 0; i < A.m; i++) {
        auto e = Bx.best(M[i]);
        y.x += e.x;
        y.joint += e.joint;
        y.d += e.d;
        y.r += e.r;
    }
    if (y.r > cut * unit || y.h + y.x > (cut - Bx.parity) * unit)
        return false;
    count[1]++;
    return true;
}
// Signed partial sums by binary doubling. Last coordinate remains negative.
// The bit on coordinate i toggles its contribution from -h[i] to +h[i].
inline void all_values(const List &h, int len, int *q){
    assert(0<=len && len<=B-1);
    q[0]=0;
    for(int i=0;i<len;i++)q[0]-=h[i];
    for(int i=0;i<len-1;i++){
        int k=1<<i;
        for(int j=0;j<k;j++)q[j+k]=q[j]+2*h[i];
    }
#ifdef TEST_ALL
    for(int x=0;x<(1<<max(0,len-1));x++){
        int v=0;
        for(int i=0;i<len;i++)v+=(x>>i&1)?h[i]:-h[i];
        assert(v==q[x]);
    }
#endif
}
int sign_sums(const Form &A,const Form &Bx,const Totals &x){
    int u[D]{},q[D];
    for(int j=0;j<A.m-1;j++){
        all_values(x.H[j],Bx.m-1,q);
        for(int i=0;i<Bx.z;i++)u[i]+=abs(q[i]);
    }
    return *max_element(u,u+Bx.z);
}

// Match distinct upper coordinates for (4). A descending subset loop
// ensures that the current row is used at most once.
int aligned(const Form &A, const Form &Bx, const Totals &x) {
    int g[1 << (B - 1)]{};
    int q = Bx.m - 1;
    for (int k = 0; k < A.m - 1; k++)
        for (int m = (1 << q) - 1; m > 0; m--)
            for (int t = m; t; t &= t - 1) {
                int v = __builtin_ctz(t);
                g[m] = max(g[m], abs(x.H[k][v]) + g[m ^ (1 << v)]);
            }
    return g[(1 << q) - 1];
}

namespace profiles {
I coupling(const Form &, const Form &, const Totals &);
bool expensive(const Form &, const Form &, const Totals &, I, I &);
} // namespace profiles
// Check a partial table before extending it. The layer counters
// record work only. No intermediate count is needed for correctness.
bool valid(Form &A, Form &U, const Matrix &m, Totals &x, Totals &y) {
    auto out = stage[A.m][U.m];
    out[0]++;
    if (!amounts(A, U, m.rows, x, out + 1))
        return false;
    if (!amounts(U, A, m.cols, y, out + 3))
        return false;
    int r = 0;
    for (int i = 0; i < A.m; i++)
        r += extra(m.rows[i]);
    if (roundup(x.x, A.mass - r) + roundup(y.x, U.mass - r) > cut)
        return false;
    out[5]++;

    // Number of disjoint pairs in cells, for the strengthened parity bound.
    int lost = 0;
    for (int i = 0; i < A.m; i++) {
        auto w = m.rows[i];
        while (w) {
            lost += int(w & 63) / 2;
            w >>= 6;
        }
    }
    assert(lost <= r && lost <= min(A.parity, U.parity));
    const int cap = cut - A.parity - U.parity + lost;
    for (int i = 0; i < A.m - 1; i++) {
        int w = 0;
        for (int j = 0; j < U.m - 1; j++)
            w += abs(x.H[i][j]);
        if (w > cap)
            return false;
    }
    if ((U.z <= A.z ? sign_sums(A, U, x) : sign_sums(U, A, y)) > cap)
        return false;
    out[6]++;
    x.mass = A.mass - r;
    y.mass = U.mass - r;
    I lim = cut * unit - max({x.x + y.d, y.x + x.d, (x.joint + y.joint) / 2});
    if (lim < 0)
        return false;
    // When either one-sided mean is already small enough no
    // uniform coupling can beat the remaining allowance.
    if (min(x.h, y.h) > lim) {

        if (A.m + U.m < 8) {
            x.paired = (U.m <= A.m ? aligned(A, U, x) : aligned(U, A, y)) * unit;
            if (x.paired > lim)
                return false;
        } else {
            if (profiles::expensive(A, U, x, lim, x.paired))
                return false;
            x.exact = x.paired;
        }
    }
    if (!x.paired && A.m + U.m <= 12)
        x.paired = (U.m <= A.m ? aligned(A, U, x) : aligned(U, A, y)) * unit;
    if (x.paired > lim)
        return false;
    out[7]++;
    return true;
}

string label(int x) {
    return string(1, x <= 9 ? '0' + x : x >= 36 ? 'A' + x - 36 : 'a' + x - 10);
}
long long hits = 0, primary = 0, grids = 0;
bool grid42 = false;
void report() {
    for (int i = 1; i <= B; i++)
        for (int j = 1; j <= B; j++)
            if (stage[i][j][0]) {
                cout << "layer " << i << "x" << j;
                for (int s = 0; s < 8; s++)
                    cout << " " << stage[i][j][s];
                cout << endl;
            }
    long long total = 0;
    for (int i = 1; i <= B; i++)
        for (int j = 1; j <= B; j++)
            total += stage[i][j][0];
    cout << "states " << total << " memo " << computed << " splits " << lines << " hits " << hits
         << " CPU " << double(clock()) / CLOCKS_PER_SEC << endl;
}
// For small frontiers enumerate joint distributions and test profile caps.
namespace profiles {
constexpr int Z = 256;
using Cost = array<array<int, Z>, Z>;
int value(const List &h, int mask, int len) {
    int v = 0;
    for (int i = 0; i < len; i++)
        v += (mask >> i & 1) ? h[i] : -h[i];
    return v;
}

// A permutation of repeated sign lists can be stored using buckets.
// Give each sign vector of the shorter list exactly n/m partners.
// Capacitated Hungarian algorithm. The lower bound needs only feasibility.
// c[i][j] is the value of assigning item i to bucket j. u,v are
// potentials for the costs -c. The insertion starts at a free item.
int quota(const Cost &c, int n, int m) {
    assert(m > 0 && n >= m && n <= Z && n % m == 0);
    if (m == 1) {
        int r = 0;
        for (int i = 0; i < n; i++)
            r += c[i][0];
        return r;
    }
    const int d = n / m;
    int count[Z]{}, belong[Z], which[Z], members[Z];
    I u[Z]{}, v[Z]{};
    const I huge = 100000;
    for (int i = 0; i < n; i++) {
        I slack[Z], delta = 0;
        int prev[Z], seen[Z], order[Z], used = 0;
        belong[i] = -1;
        for (int j = 0; j < m; j++) {
            slack[j] = -c[i][j] - v[j];
            prev[j] = i;
            seen[j] = 0;
        }
        // A visited full bucket gives access to all its d items.
        int b = 0;
        while (true) {
            I small = huge;
            for (int j = 0; j < m; j++)
                if (!seen[j] && (slack[j] < small || (slack[j] == small && count[j] < count[b]))) {
                    small = slack[j];
                    b = j;
                }
            assert(-huge < small && small < huge);
            delta = small;
            if (count[b] < d)
                break;
            seen[b] = 1;
            order[used++] = b;
            for (int k = 0; k < d; k++) {
                int a = members[d * b + k];
                for (int j = 0; j < m; j++)
                    if (!seen[j]) {
                        I w = delta - c[a][j] - u[a] - v[j];
                        if (w < slack[j])
                            slack[j] = w, prev[j] = a;
                    }
            }
        }
        u[i] = delta;
        for (int j = 0; j < used; j++) {
            int x = order[j];
            I change = delta - slack[x];
            v[x] -= change;
            for (int k = 0; k < d; k++)
                u[members[x * d + k]] += change;
        }
        // Backtrack along the augmenting path. The free slot moves
        // from the final bucket to the new item through its predecessors.
        int pos = b * d + count[b]++;
        for (int hops = 0;; hops++) {
            assert(hops < m);
            assert(b >= 0 && b < m);
            int k = prev[b];
            assert(k >= 0 && k <= i && pos >= 0 && pos < n);
            int next = belong[k];
            members[pos] = k;
            belong[k] = b;
            if (next == -1) {
                which[k] = pos;
                break;
            }
            b = next;
            swap(pos, which[k]);
        }
    }
    // Recompute the sum from assignments and verify every capacity.
    int score = 0;
    int verify[Z]{};
    for (int i = 0; i < n; i++) {
        int b = belong[i];
        assert(0 <= b && b < m);
        verify[b]++;
        score += c[i][b];

        for (int j = 0; j < m; j++)
            assert(u[i] + v[j] <= -c[i][j]);
        assert(u[i] + v[b] == -c[i][b]);
    }
    for (int j = 0; j < m; j++)
        assert(verify[j] == d);
    return score;
}

// Construct the rectangular table of absolute upper scores. Columns
// are the less numerous signs. Fix the last sign if the list is nonempty.
I coupling(const Form &A, const Form &U, const Totals &x) {
    assert(A.z >= U.z && A.z <= Z);
    Cost P;
    for (int j = 0; j < U.z; j++) {
        List h;
        for (int i = 0; i < A.m - 1; i++)
            h[i] = value(x.H[i], j, U.m - 1);
        int f[Z];
        f[0] = A.m <= 1 ? 0 : -h[A.m - 2];
        for (int k = 0; k < A.m - 2; k++) {
            for (int i = 0; i < (1 << k); i++) {
                f[i + (1 << k)] = f[i] + h[k];
                f[i] -= h[k];
            }
        }
        for (int i = 0; i < A.z; i++) {
            P[i][j] = abs(f[i]);
#ifdef CHECK_TABLES
            assert(P[i][j] == abs(value(h, i, A.m - 1)));
#endif
        }
    }
    return quota(P, A.z, U.z) * (unit / A.z);
}

// A pair of profiles at the actual number Z of sign representatives.
// The largest profiled block has nine leaves. With n <= 44, a sum of
// complete block scores, including discounted scores, is at most 4n <= 176.
template <int Z> struct Point {
    array<unsigned char, Z> plain{}, disc{};
    auto operator<=>(const Point &) const = default;
    int sum(bool d) const {
        auto &v = d ? disc : plain;
        return accumulate(v.begin(), v.end(), 0);
    }

    void add(const Point &b) {
        for (int i = 0; i < Z; i++) {
            plain[i] += b.plain[i];
            disc[i] += b.disc[i];
        }
    }
    void subtract(const Point &b) {
        for (int i = 0; i < Z; i++) {
            assert(plain[i] >= b.plain[i] && disc[i] >= b.disc[i]);
            plain[i] -= b.plain[i];
            disc[i] -= b.disc[i];
        }
    }
    bool fits(const Point &limit) const {
        unsigned char failed = 0;
        for (int i = 0; i < Z; i++)
            failed |= (plain[i] > limit.plain[i]) | (disc[i] > limit.disc[i]);
        return failed == 0;
    }
};
// A budget is only a reason to continue the search with a finer split.
// Anything left unresolved at the end makes the program fail.
struct Full {};
struct Early {};
long long attempt = 1000000000LL;
long long queries = 0, passes = 0, skips = 0, pruned = 0, baseline = 0;
long long elements = 0, combinations = 0, filtered[6]{}, npairs = 0;
template <int Z> struct Bag {
    using P = Point<Z>;
    struct Item {
        const P *pt;
        int a, d;
    };
    struct Local {
        P low;
        int a, d;
        vector<Item> choices;
    };
    const Form &t;
    // A cache shared only by trees with the same upper topology.
    // Release entire tables only between calls to create().
    struct Stored {
        vector<P> points;
        Local stats;
    };
    using Cache = map<Mask, Stored>;
    inline static map<const void *, Cache, less<const void *>> blocks;
    inline static size_t usage = 0;
    Cache &saved;
    vector<Local> parts;
    int lowA = 0, lowD = 0;
    P floor{};
    Bag(const Form &f) : t(f), saved(blocks[f.memo]) { assert(f.z == Z); }

    // One pair of score lists per colored tree, merging equal pairs.
    const vector<P> &block(Mask s) {
        auto [it, fresh] = saved.try_emplace(s);
        auto &out = it->second.points;
        if (!fresh)
            return out;
        assert(sz(s) >= 1 && sz(s) <= 9);
        if (sz(s) == 1) {
            out.push_back({});
            return out;
        }
        Form::subsets(s, [&](Mask a, Mask b) {
            List h;
            t.terms(h, a, b);
            int d = extra(s) - extra(a) - extra(b), par = sz(a) * sz(b) % 2;
            P term;
            for (int j = 0; j < Z; j++) {
                int w = abs(value(h, j, t.m - 1));
                term.plain[j] = w;
                term.disc[j] = max(w - d, par);
            }
            auto &x = block(a);
            auto &y = block(b);
            for (auto q : x) {
                q.add(term);
                for (auto &v : y) {
                    P w = q;
                    w.add(v);
                    out.push_back(w);
                }
            }
        });
        sort(out.begin(), out.end());
        out.erase(unique(out.begin(), out.end()), out.end());
        // Replacement by a componentwise smaller pair preserves all
        // upper limits. Testing just the first 64 suffices as a speedup.
        // Ties in the sorting key are ordered by their original index.
#ifndef KEEP_DOMINATED
        if (Z <= 64 && out.size() >= 2) {
            vector<pair<int, int>> order;
            for (int i = 0; i < (int)out.size(); i++)
                order.emplace_back(out[i].sum(false) + out[i].sum(true), i);
            sort(order.begin(), order.end());
            vector<P> kept;
            for (auto [val, i] : order) {
                bool discard = false;
                for (size_t j = 0; j < min<size_t>(kept.size(), 64); j++) {
                    if (kept[j].fits(out[i])) {
                        discard = true;
                        break;
                    }
                }
                if (discard)
                    pruned++;
                else
                    kept.push_back(out[i]);
            }
            out.swap(kept);
        }
#endif
        elements += out.size();
        usage += out.capacity() * sizeof(P) + 96;
        return out;
    }

    // Before summing the blocks, find the separate coordinate and total
    // minima in each. These lower bounds apply to every possible choice.
    void collect(const Vec &s, int count) {
        for (int i = 0; i < count; i++) {
            auto &pool = block(s[i]);
            auto &p = saved.at(s[i]).stats;
            if (p.choices.empty()) {
                p.choices.reserve(pool.size());
                p.low.plain.fill(255);
                p.low.disc.fill(255);
                p.a = 100000;
                p.d = 100000;
                for (auto &q : pool) {
                    for (int j = 0; j < Z; j++) {
                        p.low.plain[j] = min(p.low.plain[j], q.plain[j]);
                        p.low.disc[j] = min(p.low.disc[j], q.disc[j]);
                    }
                    int a = q.sum(false), d = q.sum(true);
                    p.a = min(p.a, a);
                    p.d = min(p.d, d);
                    p.choices.push_back({&q, a, d});
                }
                sort(p.choices.begin(), p.choices.end(), [](auto &a, auto &b) { return a.a < b.a; });
                usage += p.choices.capacity() * sizeof(Item) + sizeof(Local);
            }
            lowA += p.a;
            lowD += p.d;
            floor.add(p.low);
            parts.push_back(p);
        }
    }

    // Keep one pair of lists per distinct partial sum. For a candidate
    // add the lower bounds of all blocks still missing.
    vector<P> combine(int plain, int disc, P limits) {
        if (lowA > plain || lowD > disc || !floor.fits(limits))
            return {};
        for (int pass = 0; pass < 3; pass++) {
            bool changed = false;
            for (auto &p : parts) {
                auto guard = limits;
                guard.subtract(floor);
                guard.add(p.low);
                size_t pruned = erase_if(p.choices, [&](auto &u) {
                    return u.a - p.a > plain - lowA || u.d - p.d > disc - lowD || !u.pt->fits(guard);
                });
                if (p.choices.empty())
                    return {};
                if (pruned) {
                    lowA -= p.a;
                    lowD -= p.d;
                    floor.subtract(p.low);
                    p.a = p.d = 100000;
                    p.low.plain.fill(255);
                    p.low.disc.fill(255);
                    for (auto &u : p.choices) {
                        p.a = min(p.a, u.a);
                        p.d = min(p.d, u.d);
                        for (int j = 0; j < Z; j++) {
                            p.low.plain[j] = min(p.low.plain[j], u.pt->plain[j]);
                            p.low.disc[j] = min(p.low.disc[j], u.pt->disc[j]);
                        }
                    }
                    lowA += p.a;
                    lowD += p.d;
                    floor.add(p.low);
                    if (lowA > plain || lowD > disc || !floor.fits(limits))
                        return {};
                    changed = true;
                }
            }
            if (!changed)
                break;
        }

        sort(parts.begin(), parts.end(),
             [](auto &a, auto &b) { return a.choices.size() < b.choices.size(); });
        vector<P> cur(1);
        for (auto &part : parts) {
            lowA -= part.a;
            lowD -= part.d;
            floor.subtract(part.low);
            P guard = limits;
            guard.subtract(floor);
            vector<P> next;
            for (auto &x : cur) {
                int a = plain - lowA - x.sum(false), d = disc - lowD - x.sum(true);
                for (auto &y : part.choices) {
                    if (y.a > a)
                        break;
                    if (y.d > d)
                        continue;
                    combinations++;
                    if (combinations - baseline > attempt ||
                        (attempt <= 30000000 && next.size() > 50000))
                        throw Early{};
                    if (combinations - baseline > 30000000 || next.size() > min(1900000, 15000000 / Z))
                        throw Full{};
                    auto v = x;
                    v.add(*y.pt);
                    if (v.fits(guard))
                        next.push_back(v);
                }
            }
            sort(next.begin(), next.end());
            next.erase(unique(next.begin(), next.end()), next.end());
            cur.swap(next);
            if (cur.empty())
                break;
        }
        return cur;
    }
};
// A bit in a row of words represents a single second-side profile pair.
// A row specifies a coordinate and an inclusive upper limit. Prefix
// unions give the sets of points meeting those limits.
template <int Z> struct Filter {
    const vector<Point<Z>> &p;
    int count;
    using Word = uint64_t;
    vector<Word> words;
    vector<int> size;
    int width;
    Filter(const vector<Point<Z>> &v) : p(v) {
        assert(!p.empty() && p.size() <= 2000000);
        count = int(p.size());
        width = (count + 63) / 64;
        size.assign((cut + 1) * Z * 2, 0);
        words.assign(size.size() * width, 0);
        for (int j = 0; j < 2 * Z; j++) {
            for (int k = 0; k < count; k++) {
                int x = j < Z ? p[k].plain[j] : p[k].disc[j - Z];
                int idx = (cut + 1) * j + x;
                assert(x <= cut);
                words[idx * width + k / 64] |= Word(1) << (k % 64);
                size[idx]++;
            }
            for (int i = 1; i <= cut; i++) {
                int idx = (cut + 1) * j + i;
                for (int k = 0; k < width; k++)
                    words[idx * width + k] |= words[(idx - 1) * width + k];
                size[idx] += size[idx - 1];
            }
        }
    }
    bool any(const Point<Z> &q) {
        int idx[2 * Z], n = 0;
        for (int i = 0; i < 2 * Z; i++) {
            int j = (cut + 1) * i + (i < Z ? q.plain[i] : q.disc[i - Z]);
            if (!size[j])
                return false;
            if (size[j] == count)
                continue;
            idx[n] = j;
            if (size[j] < size[idx[0]])
                swap(idx[n], idx[0]);
            n++;
        }
        npairs++;
        for (int k = 0; k < width; k++) {
            Word w = ~Word(0);
            for (int i = 0; i < n && w; i++)
                w &= words[idx[i] * width + k];
            if (w)
                return true;
        }
        return false;
    }
};
template <int Z>
vector<Point<Z>> create(const Form &t, const Vec &s, int n, I a, I d, const int *x, const int *y) {
    Point<Z> p;
    for (int i = 0; i < Z; i++) {
        if (x[i] < 0 || y[i] < 0)
            return {};
        p.plain[i] = x[i];
        p.disc[i] = y[i];
    }
    if (Bag<Z>::usage > 24000000) {
        Bag<Z>::blocks.clear();
        Bag<Z>::usage = 0;
    }
    Bag<Z> bag(t);
    bag.collect(s, n);
    return bag.combine(a / (unit / Z), d / (unit / Z), p);
}
template <class F> auto sized(int z, F f) {
    switch (z) {
    case 1:
        return f.template operator()<1>();
    case 2:
        return f.template operator()<2>();
    case 4:
        return f.template operator()<4>();
    case 8:
        return f.template operator()<8>();
    case 16:
        return f.template operator()<16>();
    case 32:
        return f.template operator()<32>();
    case 64:
        return f.template operator()<64>();
    case 256:
        return f.template operator()<256>();
    case 128:
        return f.template operator()<128>();
    default:
        abort();
    }
}

// Build the absolute upper scores, use (4), then check the lists.
// Declining the list test always retains a possible exception.
// Compress the P matrix only. Two words with identical restrictions
// on the active coordinates up to a global sign give the same row or
// column of |x H y|. Each class has the same size. A profile still
// has entries on all its words.
struct Representatives {
    int member[Z]{}, word[Z]{}, count = 0;
    Representatives(int n, unsigned mask) {
        int where[Z];
        fill_n(where, Z, -1);
        unsigned top = mask ? bit_floor(mask) : 0;
        for (int i = 0; i < n; i++) {
            unsigned x = i & mask;
            if (x & top)
                x ^= mask;
            assert(x < unsigned(n));
            if (where[x] < 0) {
                word[count] = x;
                where[x] = count++;
            }
            member[i] = where[x];
        }
        assert(count == (1 << max(0, popcount(mask) - 1)));
        int totals[Z]{};
        for (int i = 0; i < n; i++)
            ++totals[member[i]];
        for (int i = 0; i < count; i++)
            assert(totals[i] == n / count);
    }
};
bool feasible(Form &A, Form &U, const Matrix &m, bool early = false, I *remember = nullptr) {
    baseline = combinations;
    assert(A.z <= Z && U.z <= Z);
    for (int a : A.sizes)
        if (a > 9)
            return true;
    for (int b : U.sizes)
        if (b > 9 && !early)
            return true;
    Totals x, y;
    long long tmp[2] = {};
    assert(amounts(A, U, m.rows, x, tmp) && amounts(U, A, m.cols, y, tmp));
    int r = 0;
    for (int i = 0; i < A.m; i++)
        r += extra(m.rows[i]);
    unsigned rm = 0, cm = 0;
    for (int i = 0; i < A.m - 1; i++)
        for (int j = 0; j < U.m - 1; j++)
            if (x.H[i][j]) {
                rm |= 1u << i;
                cm |= 1u << j;
            }
    Representatives M(A.z, rm), N(U.z, cm);
    int a = M.count, b = N.count;
    Cost P;
    int px[Z]{}, py[Z]{};
    I sx[Z]{};
    for (int j = 0; j < b; j++) {
        List h{};
        for (int t = 0; t < A.m - 1; t++)
            h[t] = value(x.H[t], N.word[j], U.m - 1);
        for (int i = 0; i < a; i++) {
            int v = abs(value(h, M.word[i], A.m - 1));
            assert(v <= cut);
            P[i][j] = v;
            px[j] = max(px[j], v);
            py[i] = max(py[i], v);
            sx[j] += v * (unit / a);
        }
    }
    I g;
    if (remember && *remember >= 0)
        g = *remember;
    else if (a >= b)
        g = quota(P, a, b) * (unit / a);
    else {
        Cost transpose;
        for (int j = 0; j < b; j++)
            for (int i = 0; i < a; i++)
                transpose[j][i] = P[i][j];
        g = quota(transpose, b, a) * (unit / b);
    }
    if (remember)
        *remember = g;
#ifdef CHECK_REP
    for (int j = 0; j < U.z; j++)
        for (int i = 0; i < A.z; i++) {
            List h{};
            for (int r = 0; r < A.m - 1; r++)
                h[r] = value(x.H[r], j, U.m - 1);
            assert(abs(value(h, i, A.m - 1)) == P[M.member[i]][N.member[j]]);
        }
    assert(g == (A.z >= U.z ? coupling(A, U, x) : coupling(U, A, y)));
#endif
    if (g + max({x.d + y.x, x.x + y.d, (x.joint + y.joint) / 2}) > unit * cut) {
        filtered[0]++;
        return false;
    }
    int tx = cut - roundup(y.x, U.mass - r), ty = cut - roundup(x.x, A.mass - r);
    int lx[Z], ly[Z], dx[Z], dy[Z];
    for (int i = 0; i < A.z; i++) {
        ly[i] = min(ty, cut - A.parity - py[M.member[i]]);
        dy[i] = cut;
    }
    for (int j = 0; j < U.z; j++) {
        int k = N.member[j];
        I lo = unit * cut - sx[k] - y.d, ld = unit * cut - sx[k] - y.x;
        if (min(lo, ld) < 0)
            return false;
        lx[j] = min({int(lo / unit), tx, cut - U.parity - px[k]});
        dx[j] = int(ld / unit);
    }
    vector<unsigned char> L;
    sized(U.z, [&]<int Q>() {
        auto pool = create<Q>(U, m.rows, A.m, unit * cut - g - y.d, unit * cut - g - y.x, lx, dx);
        L.reserve(pool.size() * 2 * Q);
        for (auto &u : pool) {
            L.insert(L.end(), u.plain.begin(), u.plain.end());
            L.insert(L.end(), u.disc.begin(), u.disc.end());
        }
        return true;
    });
    if (L.empty()) {
        filtered[1]++;
        return false;
    }
    // For every first-side pair, derive the joint limits on both
    // second-side lists. Keep only limits with admissible means.
    // The early test needs only one such pair. In the full test, use
    // the coordinate maxima of the surviving limits to build the
    // opposite list, then test each pair of limits simultaneously.
    int top[Z]{}, discounted[Z]{};
    I upper = 0, reduced = 0;
    vector<unsigned char> caps;
    for (size_t z = 0; z < L.size(); z += U.z * 2) {
        auto u = L.data() + z;
        int h = *max_element(u, u + U.z);
        I avg = 0, discount = 0;
        int ux[Z]{}, ud[Z]{};
        for (int j = 0; j < U.z; j++) {
            int k = N.member[j];
            ux[k] = max(ux[k], int(u[j]));
            ud[k] = max(ud[k], int(u[U.z + j]));
        }
        int shortA[Z], shortD[Z];
        for (int i = 0; i < a; i++) {
            int c = cut - h, d = cut;
            for (int j = 0; j < b; j++) {
                c = min(c, cut - P[i][j] - ud[j]);
                d = min(d, cut - P[i][j] - ux[j]);
            }
            c -= (c ^ (U.mass - r)) & 1;
            d -= (d ^ U.mass) & 1;
            if (c < 0 || d < U.parity) {
                avg = -1;
                break;
            }
            avg += c * (unit / a);
            discount += d * (unit / a);
            shortA[i] = c;
            shortD[i] = d;
        }
        if (avg < y.x || discount < y.d || avg + discount < y.joint)
            continue;
        if (early) {
            passes++;
            return true;
        }
        if (attempt <= 30000000 && caps.size() > 500000)
            throw Early{};
        if (caps.size() > 30000000)
            throw Full{};
        for (int i = 0; i < A.z; i++) {
            int cx = shortA[M.member[i]], cd = shortD[M.member[i]];
            top[i] = max(top[i], cx);
            discounted[i] = max(discounted[i], cd);
        }
        upper = max(upper, avg);
        reduced = max(reduced, discount);
        for (int i = 0; i < A.z; i++)
            caps.push_back(shortA[M.member[i]]);
        for (int i = 0; i < A.z; i++)
            caps.push_back(shortD[M.member[i]]);
    }
    if (caps.empty())
        return false;
    for (int i = 0; i < A.z; i++) {
        ly[i] = min(ly[i], top[i]);
        dy[i] = min(dy[i], discounted[i]);
    }
    return sized(A.z, [&]<int Q>() {
        auto R = create<Q>(A, m.cols, U.m, min(upper, unit * cut - g - x.d),
                           min(reduced, unit * cut - g - x.x), ly, dy);
        if (R.empty()) {
            filtered[2]++;
            return false;
        }
        Filter<Q> index(R);
        for (size_t z = 0; z < caps.size(); z += 2 * Q) {
            Point<Q> lim;
            copy_n(caps.data() + z, Q, lim.plain.begin());
            copy_n(caps.data() + z + Q, Q, lim.disc.begin());
            if (index.any(lim)) {
                filtered[4]++;
                return true;
            }
        }
        filtered[3]++;
        return false;
    });
}
void report() {
    cout << "early " << queries << " possible " << passes << " skips " << skips << " pruned " << pruned
         << endl;
    cout << "profiles " << elements << " combinations " << combinations << " pairs " << npairs
         << " discarded";
    for (int i = 0; i < 4; i++)
        cout << " " << filtered[i];
    cout << " kept " << filtered[4] << endl;
}
} // namespace profiles

// Enumerate all pairs of size-labelled upper trees.
// Ignore all-zero rows and columns in the upper matrix for the coupling.
// Uniform signs in those positions can be supplied independently. If the
// entire matrix is zero, the coupling value is zero. Keep one sign fixed
// on either active side and restore independent global reversals.
namespace profiles {
long long easy = 0, hard = 0;
bool expensive(const Form &a, const Form &b, const Totals &x, I room, I &floor) {
    if (room < 0)
        return true;
    unsigned rr = 0, cc = 0;
    for (int i = 0; i < a.m - 1; i++)
        for (int j = 0; j < b.m - 1; j++)
            if (x.H[i][j]) {
                rr |= 1u << i;
                cc |= 1u << j;
            }
    if (!rr)
        return false;
    int r = __builtin_popcount(rr), c = __builtin_popcount(cc);
    bool trans = r < c;
    if (trans) {
        swap(rr, cc);
        swap(r, c);
    }
    int rows = 1 << (r - 1), cols = 1 << (c - 1);
    List H[B]{};
    int u = 0;
    for (unsigned i = rr; i; i &= i - 1) {
        int v = 0;
        int p = __builtin_ctz(i);
        for (unsigned j = cc; j; j &= j - 1) {
            int q = __builtin_ctz(j);
            H[u][v++] = trans ? x.H[q][p] : x.H[p][q];
        }
        ++u;
    }
    Cost P;
    int remaining[Z], penalty[Z]{};
    fill_n(remaining, cols, rows / cols);
    int target = int(room / (unit / rows));
    int greedy = 0;
    for (int i = 0; i < rows; i++) {
        int f[Z];
        List w{};
        for (int t = 0; t < r; t++) {
            int eps = (i >> t & 1) ? 1 : -1;
            for (int j = 0; j < c; j++)
                w[j] += eps * H[t][j];
        }
        f[0] = -w[c - 1];
        for (int k = 0; k < c - 1; k++)
            for (int j = 0; j < (1 << k); j++) {
                f[j + (1 << k)] = f[j] + w[k];
                f[j] -= w[k];
            }
        int best = -1;
        for (int j = 0; j < cols; j++) {
            P[i][j] = abs(f[j]);
            best = max(best, P[i][j] - penalty[j]);
        }
#ifdef CHECK_SIGNS
        // Cross-check every compressed entry with the defining double sum.
        for (int j = 0; j < cols; j++) {
            int k = 0;
            for (int p = 0; p < r; p++)
                for (int q = 0; q < c; q++)
                    k += (i >> p & 1 ? 1 : -1) * (j >> q & 1 ? 1 : -1) * H[p][q];
            assert(abs(k) == P[i][j]);
        }
#endif
        // Every choice consumes at most the available quota of a bucket.
        // Unassigned rows can always use the remaining slots
        // and cannot lower the sum, since entries are nonnegative.
        int j = 0;
        while (j < cols && (P[i][j] != best || penalty[j]))
            ++j;
        assert(j < cols && remaining[j] > 0);
        if (!--remaining[j])
            penalty[j] = 10000;
        greedy += P[i][j];
        assert(greedy >= 0 && greedy <= rows * choose(n));
        if (greedy > target) {
            ++easy;
            return true;
        }
    }
    ++hard;
    for (int j = 0; j < cols; j++)
        assert(!remaining[j]);
    int sum = quota(P, rows, cols);
    floor = sum * (unit / rows);
    return sum > target;
}
} // namespace profiles

constexpr int threshold = 7;

map<string, unique_ptr<Form>> cache;
Form &form(const string &s) {
    auto [it, fresh] = cache.try_emplace(s);
    if (fresh)
        it->second = make_unique<Form>(s);
    return *it->second;
}
int largest(const Form &a) {
    return max_element(a.sizes.begin(), a.sizes.begin() + a.m) - a.sizes.begin();
}
// With both sides small we use the full paired-list test instead.
// Larger blocks go first to the ordinary splitting routine.
bool check(Form &p, Form &q, const Matrix &v, I *remember = nullptr) {
    const int k = p.sizes[largest(p)];
    if (k > 9 || (k == 9 && q.m > 6) || (k == 8 && q.m > 7))
        return true;
    profiles::queries++;
    try {
        return profiles::feasible(p, q, v, true, remember);
    } catch (const profiles::Full &) {
        profiles::skips++;
        return true;
    }
}

long long survived = 0;
set<pair<string, string>> endshapes;
int atindex(string s, int i) {
    for (int j = 0; j < int(s.size()); j++)
        if (isalnum(s[j]) && !(i--))
            return j;
    abort();
}
// Precompute the exact new contribution on the split side.
struct Move {
    Mask child;
    I r, mean, disc, joint;
};
using Moves = vector<Move>;
using Handle = shared_ptr<const Moves>;
map<const void *, unordered_map<Mask, Handle>, less<const void *>> choices;
size_t liveMoves = 0;
long long listsCleared = 0;
Handle moves(Mask v, Form &t) {
    // A cache eviction forgets a computed list. Every edge remains
    // available and current iterators own a separate reference.
    if (liveMoves >= 1600000) {
        choices.clear();
        liveMoves = 0;
        ++listsCleared;
    }
    auto [it, ok] = choices[t.memo].try_emplace(v);
    if (ok) {
        auto values = make_shared<Moves>();
        Form::subsets(v, [&](Mask a, Mask b) {
            Weight c = t.best(a) + t.best(b) + t.price(a, b);
            values->push_back({a, c.r, c.x, c.d, c.joint});
        });
        sort(values->begin(), values->end(), [](const auto &a, const auto &b) { return a.r < b.r; });
        liveMoves += values->capacity();
        it->second = values;
    }
    return it->second;
}
// Memoize complete pairs of frontier shapes and cell counts. A match
// is exact, after reordering children at some upper vertices. No sorting
// of unrelated leaves. Collisions only discard an old cache entry.
namespace samecase {
struct Entry {
    Mask shape;
    Vec rows;
    bool operator==(const Entry &) const = default;
};
constexpr size_t capacity = 1 << 17;
vector<Entry> bank(capacity);
long long found = 0, tried = 0;

// Reorder the leaves by child interchanges only. The preorder code
// has a one at each internal vertex and a zero at each leaf. A leading
// sentinel one records the length. perm gives old indices in new order.
Mask order(const Form &t, const Vec &colors, List &perm) {
    Mask code[B]{};
    for (int j = 0; j < t.m; j++)
        perm[j] = j;
    for (auto [x, y] : t.split) {
        int a = __builtin_ctz(x), b = __builtin_ctz(y);
        int p = __builtin_popcount(x), q = __builtin_popcount(y);
        assert(a + p == b && b + q <= t.m);
        Mask u = code[a], v = code[b];
        bool flip = p > q || (p == q && u > v);
        if (p == q && u == v) {
            for (int j = 0; j < p; j++) {
                auto left = colors[perm[a + j]], right = colors[perm[b + j]];
                if (left != right) {
                    flip = left > right;
                    break;
                }
            }
        }
        if (flip) {
            rotate(perm.begin() + a, perm.begin() + b, perm.begin() + b + q);
            swap(u, v);
            swap(p, q);
        }
        code[a] = (Mask(1) << (2 * (p + q) - 2)) | (u << (2 * q - 1)) | v;
    }
    return (Mask(1) << (2 * t.m - 1)) | code[0];
}
Vec remap(const Vec &v, int nr, int nc, const List &perm) {
    Vec u{};
    for (int i = 0; i < nr; i++)
        for (int j = 0; j < nc; j++)
            u[i] |= one(j) * cell(v[i], perm[j]);
    return u;
}
bool covered(const Form &a, const Form &b, const Matrix &m) {
    if (a.m + b.m < 7)
        return false;
    ++tried;
    List I{}, J{};
    order(b, m.cols, J);
    auto u = remap(m.rows, a.m, b.m, J);
    Mask x = order(a, u, I);
    auto v = remap(m.cols, b.m, a.m, I);
    Mask y = order(b, v, J);
    u = remap(m.rows, a.m, b.m, J);
    x = order(a, u, I);
    Entry now{(x << 20) | y, {}};
    Mask h = now.shape;
    for (int j = 0; j < a.m; j++) {
        now.rows[j] = u[I[j]];
        h = (h ^ now.rows[j]) * 0x9e3779b97f4a7c15ULL;
    }
    auto &saved = bank[h >> 47];
    // The sum of the two frontier sizes increases strictly on
    // descent. An earlier equal entry therefore cannot be an ancestor.
    if (saved == now) {
        ++found;
        return true;
    }
    saved = now;
    return false;
}
} // namespace samecase

// A nonuniform coupling test. Search for an integer-weighted sum of
// (3) in either direction and (2) at any pair of sign words. The
// floating-point search suggests weights only. Every rejection uses the
// integral dynamic program, with no finiteness assumption on the search.
// At a descendant, each split can also be read in the colors of any
// earlier frontier. A necessary condition from the earlier table is
// still necessary. Reassemble two adjacent colors when passing the
// corresponding step on the other tree.
using Law = vector<pair<Mask, Mask>>;
struct Rules {
    bool left;
    int slot;
    Law side[2];
    bool active = false;
    Mask parent = 0, chosen = 0;
};
Rules law[21];
long long screened = 0, allowed = 0;
int enforcing = 0;
Mask contract(Mask v, int k) {
    assert(0 <= k && k + 1 < B);
    Mask x =
        (v & (one(k) - 1)) + one(k) * (cell(v, k) + cell(v, k + 1)) + ((v & ~(one(k + 2) - 1)) >> w);
    assert(sz(x) == sz(v));
    return x;
}
bool legal(int depth, bool left, Mask parent, Mask child) {
    if (!enforcing)
        return true;
    ++screened;
    int todo = enforcing;
    for (int d = depth; d >= 7 && todo; d--) {
        auto &r = law[d];
        if (d < depth && r.left != left) {
            parent = contract(parent, r.slot);
            child = contract(child, r.slot);
        }
        if (r.active) {
            --todo;
            auto &a = r.side[left ? 0 : 1];
            if (!binary_search(a.begin(), a.end(), pair{parent, max(child, parent - child)}))
                return false;
        }
    }
    // When a deferred test runs at an ancestor, deeper rules may also
    // be active. They say nothing about other children of that ancestor.
    if (todo) {
        for (int d = depth + 1; d <= 20; d++)
            todo -= int(law[d].active);
        assert(todo == 0);
    }
    ++allowed;
    return true;
}

// A nonuniform coupling test. Search for an integer-weighted sum of
// (3) in either direction and (2) at any pair of sign words. The
// floating-point search suggests weights only. Every rejection uses the
// integral dynamic program, with no finiteness assumption on the search.
namespace median {
using Route = array<int, 3>;
using Vector = vector<int>;
using Row = vector<double>;
long long calls = 0, decisions = 0, trials = 0, pivots = 0;
long long loaded = 0, failed = 0, stopped = 0, costs = 0;
constexpr int scale = 1 << 18;
struct Limit {};
struct Empty {};

long long conditional=0, premium=0, gridfree=0, wonLP=0, wonDuel=0;
struct Oracle {
    // All splits of each color vector. For each split two children and
    // a cost at every word of the opposite top. Equal fee vectors may share storage.
    int depth;
    bool left;
    struct Edge {
        int a, b, h;
        Mask split;
    };
    const Form &t;
    vector<int> first{0, 0}, top, path;
    vector<Edge> edges;
    vector<unsigned char> prices;
    vector<signed char> signed_price;
    Vector delta;
    // Every retained completion with G<=cut must fit this budget.
    // Each edge cost in excess of the minimum at its parent is >=0.
    // They telescope to the total excess. Find a cheapest downward path
    // from any block and discard edges that no such path can afford.
    Vector done, active;
    void trim(const Vector &fee, int slack) {
        assert(0 <= slack && slack <= 2 * scale * 96);
        // State 1 reserves a witness of a first unbalanced split.
        // State 0 has no further constraint. The two prices differ by add[v].
        Vector gap(path.size(),slack+1), owed(path.size(),slack+1);
        for(int v:top){
            gap[v]=0;
            if(use_grid && add[v]<infinite){
                assert(add[v]>=extra_cost);
                owed[v]=min(owed[v],add[v]-extra_cost);
            }
        }
        for(int i=int(path.size())-1;i>0;--i){
            if(min(gap[i],owed[i])>slack)continue;
            for(int j=first[i];j<first[i+1];++j){
                auto &[a,b,h,z]=edges[j];
                int r=done[a]+done[b]+fee[h]-done[i];
                assert(r>=0);
                bool keep=false;
                auto send=[&](int cost, int tag){
                    assert(cost>=0);
                    if(cost>slack)return;
                    keep=true;
                    int &l=tag==1?owed[a]:gap[a];
                    int &u=tag==2?owed[b]:gap[b];
                    l=min(l,cost);u=min(u,cost);
                };
                if(gap[i]<=slack)send(gap[i]+r,0);
                if(owed[i]<=slack){
                    assert(use_grid && add[i]<infinite && good(key_of[i]) && sz(key_of[i])>=6);
                    int d=owed[i]+r-add[i];
                    if(!good(z))send(d,0);
                    else{
                        if(add[a]<infinite)send(d+add[a],1);
                        if(add[b]<infinite)send(d+add[b],2);
                    }
                }
                if(!keep)h=-1;
            }
        }
        int p = 0;
        vector<unsigned char> used(index.size());
        active.clear();
        for (int i = 1; i < int(path.size()); i++) {
            int begin = first[i];
            first[i] = p;
            if(min(gap[i],owed[i])>slack)continue;
            for (int j = begin; j < first[i + 1]; j++) {
                auto [a, b, h, leftChild] = edges[j];
                if (h < 0)
                    continue;
                edges[p++] = edges[j];
                if (!used[h]) {
                    active.push_back(h);
                    used[h] = 1;
                }
            }
            assert(p > first[i]);
        }
        first.back() = p;
        edges.resize(p);
    }

    // With three disjoint 13-leaf tops, and all opposite blocks
    // balanced in these three colors, a non-grid must break balance at
    // one of the splits of a balanced block of size at least six.
    array<unsigned,3> colors{};
    bool use_grid=false;
    bool good(Mask v)const{
        int u=sum(v,colors[0]),w=sum(v,colors[1]);
        return u==w && w==sum(v,colors[2]);
    }
    void init_colors(const Vec &rows,int nr){
        if(n!=39 || cut!=81)return;
        unsigned all=0;
        int k=0;
        for(auto z:t.split){
            for(unsigned sub:{unsigned(z.a),unsigned(z.b)}){
                if(sum(t.all,sub)!=13)continue;
                assert(!(all&sub) && k<3);
                all|=sub;
                colors[k++]=sub;
            }
        }
        if(k!=3)return;
        assert(all==((1u<<t.m)-1));
        for(int j=0;j<nr;++j)if(!good(rows[j]))return;
        use_grid=true;
        ++conditional;
    }
    vector<Mask> key_of;
    vector<int> add, branch;
    int badroot=-1;
    int extra_cost=0;
    static constexpr int infinite=500000000;
    // Each cost is an increment relative to an UNCONSTRAINED minimum.
    // Route zero denotes paying for a violating split immediately.
    void trace_bad(int v, Vector &all) const {
        assert(v>0 && add[v]<infinite);
        int tag=branch[v];
        auto [a,b,h,z]=edges[tag/3];
        all.push_back(h);
        if(tag%3==1)trace_bad(a,all);else collect(a,all);
        if(tag%3==2)trace_bad(b,all);else collect(b,all);
    }
    void non_grid(const Vector &fee){
        add.assign(path.size(),infinite);
        branch.assign(path.size(),-1);
        for(int i=1;i<int(path.size());++i){
            Mask q=key_of[i];
            if(sz(q)<6 || !good(q))continue;
            for(int k=first[i];k<first[i+1];++k){
                auto [a,b,h,z]=edges[k];
                int pen=fee[h]+done[a]+done[b]-done[i];
                assert(pen>=0);
                int tag=0;
                if(good(z)){
                    assert(good(q-z));
                    tag=add[a]<add[b]?1:2;
                    int back=min(add[a],add[b]);
                    if(back==infinite)continue;
                    pen+=back;
                }
                assert(0<=pen && pen<infinite);
                if(pen<add[i])add[i]=pen,branch[i]=3*k+tag;
            }
        }
        int j=int(min_element(top.begin(),top.end(),[&](int a,int b){return add[a]<add[b];})-top.begin());
        badroot=j;
        extra_cost=add[top[j]];
        if(extra_cost==infinite){++gridfree; throw Empty{};}
        premium+=extra_cost>0;
    }
    void collect(int v, Vector &all) const {
        if (!v)
            return;
        auto [a, b, h, leftChild] = edges[path[v]];
        all.push_back(h);
        collect(a, all);
        collect(b, all);
    }
    void record(Law &law) {
        assert(law.empty());
        for (auto [v, i] : memo)
            if (i > 0) {
                for (int k = first[i]; k < first[i + 1]; k++) {
                    Mask a = edges[k].split;
                    assert(a >= v - a);
                    law.emplace_back(v, a);
                }
            }
        sort(law.begin(), law.end());
        assert(law.size() == edges.size());
    }
    int optimize(const Vector &fee, Vector &all) {
        done.resize(path.size());
        for (int i = 1; i < int(path.size()); i++) {
            if (first[i] == first[i + 1])
                continue;
            int c = INT_MAX;
            for (int k = first[i]; k < first[i + 1]; k++) {
                auto [a, b, h, leftChild] = edges[k];
                assert(h>=0 && a<i && b<i && a>=0 && b>=0);
                int v = done[a] + done[b] + fee[h];
                if (v < c) {
                    path[i] = k;
                    c = v;
                }
            }
            done[i] = c;
        }
        int answer = 0;
        all.clear();
        if(use_grid)non_grid(fee);
        for(int i=0;i<int(top.size());++i){
            int j=top[i];
            answer+=done[j];
            if(i==badroot)trace_bad(j,all);else collect(j,all);
        }
        assert(int(all.size())==n-int(top.size()));
        assert(accumulate(all.begin(),all.end(),0,[&](int a,int b){return a+fee[b];})==answer+extra_cost);
        return answer+extra_cost;
    }
    unordered_map<Mask, int> memo;
    using Key = array<int, B + 1>;
    struct Hash {
        size_t operator()(const Key &a) const {
            size_t h = 1;
            for (auto i : a)
                h = h * 137 + i;
            return h;
        }
    };
    unordered_map<Key, int, Hash> index;
    int width;
    int split(Mask a, Mask b) {
        List h{};
        t.terms(h, a, b);
        int d = extra(a + b) - extra(a) - extra(b);
        int k = sz(a) * sz(b);
        Key f{};
        copy_n(h.begin(), t.m - 1, f.begin());
        for (int v : h)
            if (v) {
                if (v < 0)
                    for (int &x : f)
                        x = -x;
                break;
            }
        f[B - 1] = d;
        f[B] = k & 1;
        auto [at, newfee] = index.try_emplace(f, index.size());
        if (newfee) {
            size_t init = prices.size();
            if (init > 16000000)
                throw Limit{};
            prices.resize(init + width);
            delta.push_back(d);
            int sums[D];
            all_values(h,t.m-1,sums);
            signed_price.resize(signed_price.size()+t.z);
            assert(init/2+t.z==signed_price.size());
            for (int j = 0; j < t.z; j++) {
                int signed_v = sums[j];
                signed_price[init/2+j]=signed_v;
                int a0 = abs(signed_v);
                int a1 = max(a0 - d, k & 1);
                assert(a0 <= k-d && a1 <= k && k <= 81);
                prices[init + j] = a0;
                prices[init + t.z + j] = a1;
            }
        }
        return at->second;
    }
    int make(Mask v) {
        int k = sz(v);
        if (k == 1)
            return 0;
        if (k > 18)
            throw Limit{};
        auto it = memo.find(v);
        if (it != memo.end())
            return it->second;
        vector<Edge> list;
        Form::subsets(v, [&](Mask a, Mask b) {
            if (!legal(depth, left, v, a))
                return;
            int u = make(a);
            if (u < 0)
                return;
            int w = make(b);
            if (w < 0)
                return;
            list.push_back({u, w, split(a, b), a});
        });
        if (list.empty()) {
            memo.emplace(v, -1);
            return -1;
        }
        if (edges.size() + list.size() > 350000)
            throw Limit{};
        int id = int(first.size()) - 1;
        edges.insert(edges.end(), list.begin(), list.end());
        first.push_back(int(edges.size()));
        memo.emplace(v, id);
        return id;
    }
    Oracle(const Form &t, const Vec &rows, int nrows, bool left)
        : depth(t.m + nrows), left(left), t(t), width(t.z * 2) {
        for (int j = 0; j < nrows; j++)
            top.push_back(make(rows[j]));
        if (*min_element(top.begin(), top.end()) < 0)
            throw Empty{};
        path.resize(first.size() - 1);
        init_colors(rows,nrows);
        if(use_grid){
            key_of.resize(path.size());
            for(auto [v,i]:memo)if(i>0)key_of[i]=v;
        }
        active.resize(index.size());
        iota(active.begin(), active.end(), 0);
        loaded += edges.size();
        costs += index.size();
        assert(prices.size() == index.size() * width);
    }
};

// Only a heuristic for finding weights. The variables are probabilities
// and two lower bounds on the corresponding weighted sums for X and Y.
// Each new minimizing tree list supplies another linear inequality.
struct Guess {
    int m = 0, n;
    vector<Row> rows, original;
    Row reduced;
    Vector selected, basic, free_ids;
    int steps = 0;
    double goal = 0;
    static constexpr double tol = 1e-8;
    Guess(int k, const Vector &initial)
        : m(int(initial.size()) + 2), n(k + 2), reduced(m), selected(n), free_ids(initial) {
        free_ids.push_back(n - 2);
        free_ids.push_back(n - 1);
        for (int j : free_ids) {
            assert(j >= 0 && j < n && !selected[j]);
            selected[j] = 1;
        }
        reduced[m - 1] = reduced[m - 2] = 1;
        Row start(n, 1);
        start[n - 1] = start[n - 2] = 0;
        feed(start, 1);
    }
    void feed(const Row &coef, double rhs) {
        assert(int(coef.size()) == n);
        Row t(m + 1);
        for (int k = 0; k < m; k++) {
            int idx = free_ids[k];
            if (idx < n)
                t[k] = coef[idx];
        }
        t[m] = rhs;
        for (int i = 0; i < int(rows.size()); i++) {
            int idx = basic[i];
            if (idx >= n || !coef[idx])
                continue;
            double h = coef[idx];
            for (int j = 0; j <= m; j++)
                t[j] -= h * rows[i][j];
        }
        basic.push_back(n + int(basic.size()));
        original.push_back(coef);
        rows.push_back(move(t));
    }
    // Omitted plays are still available. Price them using the existing
    // slack columns. Adding one preserves primal feasibility.
    bool grow() {
        if (n == m)
            return false;
        Row price(n);
        for (int j = 0; j < m; j++) {
            int a = free_ids[j] - n;
            if (a < 0)
                continue;
            double h = reduced[j];
            for (int k = 0; k < n - 2; k++)
                price[k] += h * original[a][k];
        }
        vector<pair<double, int>> list;
        for (int k = 0; k < n - 2; k++)
            if (!selected[k] && price[k] > tol && isfinite(price[k]))
                list.emplace_back(-price[k], k);
        if (list.empty())
            return false;
        int entries = min<int>(min(32, 4 + m / 12), list.size());
        partial_sort(list.begin(), list.begin() + entries, list.end());
        for (int z = 0; z < entries; z++) {
            auto [cost, k] = list[z];
            for (int r = 0; r < int(rows.size()); r++) {
                double t = basic[r] >= n ? original[basic[r] - n][k] : 0;
                for (int j = 0; j < m; j++)
                    if (free_ids[j] >= n)
                        t += rows[r][j] * original[free_ids[j] - n][k];
                rows[r].push_back(rows[r][m]);
                rows[r][m] = t;
            }
            free_ids.push_back(k);
            reduced.push_back(-cost);
            selected[k] = 1;
            ++m;
        }
        return true;
    }
    void pivot(int r, int e) {
        if (++steps > 30000)
            throw Limit{};
        ++pivots;
        auto &a = rows[r];
        double u = 1.0 / a[e];
        for (double &x : a)
            x *= u;
        a[e] = u;
        for (auto &row : rows)
            if (&row != &a && row[e]) {
                double t = row[e];
                for (int j = 0; j <= m; j++)
                    row[j] -= t * a[j];
                row[e] = -t * u;
            }
        double t = reduced[e];
        for (int j = 0; j < m; j++)
            reduced[j] -= t * a[j];
        reduced[e] = -t * u;
        goal += t * a[m];
        swap(basic[r], free_ids[e]);
    }
    void initial() {
        for (;;) {
            if(!all_of(reduced.begin(),reduced.begin()+m,[](double d){return isfinite(d);})) throw Limit{};
            int e = int(max_element(reduced.begin(), reduced.begin() + m) - reduced.begin());
            if (reduced[e] <= tol)
                break;
            int r = -1;
            double best = 1e100;
            for (int i = 0; i < int(rows.size()); i++) {
                const auto &a = rows[i];
                if (a[e] > tol && a[m] / a[e] < best) {
                    best = a[m] / a[e];
                    r = i;
                }
            }
            if (r < 0)
                throw Limit{};
            pivot(r, e);
        }
    }
    Row solve() {
        for (;;) {
            int r = -1;
            double d = -tol;
            for (int j = 0; j < int(rows.size()); j++)
                if (rows[j][m] < d) {
                    r = j;
                    d = rows[j][m];
                }
            if (r < 0)
                break;
            int e = -1;
            double best = 1e100;
            auto &a = rows[r];
            for (int j = 0; j < m; j++)
                if (a[j] < -tol && reduced[j] / a[j] < best) {
                    e = j;
                    best = reduced[j] / a[j];
                }
            if (e < 0)
                throw Limit{};
            pivot(r, e);
        }
        while (goal <= cut + 1e-6 && grow())
            initial();
        Row out(n);
        for (int i = 0; i < int(rows.size()); i++)
            if (basic[i] < n)
                out[basic[i]] = rows[i][m];
        return out;
    }
};

// For a fixed upper word x, freeze the hidden right signs attaining Y(x).
// Each row split therefore has a single unknown bias whenever x is used,
// no matter which y is chosen. Optimize its contribution over all biases
// with known range and parity. Apply the corresponding test for a fixed y.
struct Play {
    int i, j, side, sign, p;
};
struct Face {
    Oracle &oracle;
    int side, groups, width;
    struct Data {
        int group, word, sign;
    };
    vector<Data> cols;
    struct Atom {
        int y, sgn, w;
    };
    vector<vector<Atom>> cond;
    Vector simple, live, best, fee, picks;
    Face(Oracle &oracle, const vector<Play> &options, int side, int r)
        : oracle(oracle), side(side), groups(r), width(oracle.t.z), cond(groups), simple(width),
          best(groups), fee(oracle.index.size()) {
        for (auto [i, j, id, s, z] : options) {
            int group = side ? j : i, word = side ? i : j;
            assert(word < width && group < groups);
            cols.push_back({id == side ? group : -1, word, s});
        }
    }
    // Find the minimum of a weighted sum of absolute values on
    // -d,-d+2,...,d. For the fixed row, all arguments have a common
    // parity. We may search the integers explicitly.
    int price(int h, bool details) {
        int d = oracle.delta[h];
        auto *v = &oracle.signed_price[h * width];
        int cost = 0;
        for (int i = 0; i < width; i++)
            cost += abs(v[i]) * simple[i];
        for (int i : live) {
            auto &V = cond[i];
            int ans = INT_MAX, g = 0;
            if (V.size() == 1) {
                auto e = V[0];
                int a = -e.sgn * v[e.y];
                g = clamp(a, -d, d);
                g -= ((d + g) & 1);
                ans = e.w * abs(a - g);
            } else {
                int pre = INT_MIN, post = INT_MAX;
                for (auto [y, sgn, w] : V) {
                    int a = clamp(-sgn * v[y], -d, d);
                    pre = max(a, pre);
                    post = min(a, post);
                }
                for (int j = post - ((post + d) & 1); j <= pre + ((pre + d) & 1); j += 2) {
                    int z = 0;
                    for (auto [y, sgn, w] : V)
                        z += w * abs(sgn * v[y] + j);
                    if (z >= ans)
                        break;
                    ans = z;
                    g = j;
                }
            }
#ifdef CHECK_PRICES
            for (int u = -d; u <= d; u += 2) {
                int z = 0;
                for (auto [y, sgn, w] : V)
                    z += w * abs(sgn * v[y] + u);
                assert(z >= ans);
            }
#endif
            if (details)
                best[i] = g;
            cost += ans;
        }
        return cost;
    }
    int plain(const Vector &w, Vector &out) {
        Vector weights(2 * width), detail(2 * width);
        for (int j = 0; j < int(cols.size()); j++) {
            auto [i, y, s] = cols[j];
            weights[y + (i >= 0 ? width : 0)] += w[j];
        }
        auto *z = oracle.prices.data();
        for (int h : oracle.active) {
            auto *row = z + (2 * width) * h;
            int v = 0;
            for (int j = 0; j < 2 * width; j++)
                v += row[j] * weights[j];
            fee[h] = v;
        }
        int cost = oracle.optimize(fee, picks);
        for (int h : picks) {
            auto *row = z + (2 * width) * h;
            for (int j = 0; j < 2 * width; j++)
                detail[j] += row[j];
        }
        out.resize(cols.size());
        for (int j = 0; j < int(cols.size()); j++) {
            auto [i, y, s] = cols[j];
            out[j] = detail[y + (i >= 0 ? width : 0)];
        }
        assert(inner_product(w.begin(), w.end(), out.begin(), 0LL) == cost);
        return cost;
    }
    int query(const Vector &w, Vector &out, bool sharp) {
        assert(w.size() == cols.size());
        assert(*min_element(w.begin(), w.end()) >= 0 &&
               accumulate(w.begin(), w.end(), 0LL) <= 2 * scale);
        if (!sharp)
            return plain(w, out);
        fill(simple.begin(), simple.end(), 0);
        for (auto &z : cond)
            z.clear();
        for (int j = 0; j < int(cols.size()); j++)
            if (w[j]) {
                auto [i, y, s] = cols[j];
                if (i < 0)
                    simple[y] += w[j];
                else
                    cond[i].push_back({y, s, w[j]});
            }
        live.clear();
        for (int i = 0; i < groups; i++)
            if (!cond[i].empty())
                live.push_back(i);
        for (int i : oracle.active)
            fee[i] = price(i, false);
        int total = oracle.optimize(fee, picks);
        out.assign(cols.size(), 0);
        for (int h : picks) {
            int d = oracle.delta[h];
            fill(best.begin(), best.end(), d & 1);
            int c = price(h, true);
            assert(c == fee[h]);
            auto *v = &oracle.signed_price[h * width];
            for (int i = 0; i < groups; i++)
                assert(abs(best[i]) <= d && ((d + best[i]) % 2 == 0));
            for (int j = 0; j < int(cols.size()); j++) {
                auto [i, y, s] = cols[j];
                out[j] += abs(s * v[y] + (i < 0 ? 0 : best[i]));
            }
        }
        assert(inner_product(w.begin(), w.end(), out.begin(), 0LL) == total);
        return total;
    }
};
long long dim[21][4]{};
bool attack(const Form &A, const Form &U, const Matrix &m, const Totals &x, int effort, bool sharp,
            bool show = false) {
    int depth = A.m + U.m;
    ++dim[depth][0];
    ++calls;
    try {
        if (depth > 15 || max(A.sizes[largest(A)], U.sizes[largest(U)]) > 18)
            throw Limit{};
        Oracle X(U, m.rows, A.m, true), Y(A, m.cols, U.m, false);
        int p = A.z, q = U.z;
        vector<Play> game;
        for (int j = 0; j < q; j++) {
            List h{};
            for (int u = 0; u < A.m - 1; u++)
                h[u] = profiles::value(x.H[u], j, U.m - 1);
            for (int i = 0; i < p; i++) {
                int z = profiles::value(h, i, A.m - 1);
                int s = z < 0 ? -1 : 1;
                game.push_back({i, j, 0, s, abs(z)});
                game.push_back({i, j, 1, s, abs(z)});
                if (sharp && abs(z) <= 6) {
                    game.push_back({i, j, 0, -s, -abs(z)});
                    game.push_back({i, j, 1, -s, -abs(z)});
                }
                game.push_back({i, j, 2, 1, (cut ^ A.mass ^ U.mass)&1});
            }
        }
        int k = int(game.size());
        Vector seed;
        if (k <= 100) {
            seed.resize(k);
            iota(seed.begin(), seed.end(), 0);
        } else {
            Vector top(p + q, -1);
            for (int r = 0; r < k; r++)
                if (!game[r].side) {
                    auto v = game[r];
                    for (int u : {v.i, p + v.j})
                        if (top[u] < 0 || game[top[u]].p < v.p)
                            top[u] = r;
                }
            for (int r : top) {
                assert(r >= 0);
                seed.push_back(r);
                seed.push_back(r + 1);
            }
            sort(seed.begin(), seed.end());
            seed.erase(unique(seed.begin(), seed.end()), seed.end());
        }
        Face f(X, game, 0, p), g(Y, game, 1, q);
        Vector w(k), a, b;
        int steps = 0, total = 0;
        long long best = 0;
        auto size = [&]() { return X.edges.size() + Y.edges.size(); };
        auto original = size();
        for (int cycle = 0; cycle < 5 && total < effort; cycle++) {
            auto size0 = size();
            Guess guess(k, seed);
            auto offer = [&](int id, const Vector &v) {
                Row c(k + 2);
                for (int r = 0; r < k; r++)
                    c[r] = -v[r] - (id ? 0 : game[r].p);
                c[k + id] = 1;
                guess.feed(c, 0);
            };
            for (int r = 0; r < 2; r++) {
                for (int i = 0; i < k; i++)
                    w[i] = game[i].side == r && game[i].p >= 0;
                f.query(w, a, sharp);
                g.query(w, b, sharp);
                offer(0, a);
                offer(1, b);
            }
            guess.initial();
            long long localbest = 0;
            for (int step = 0; total < effort; step++) {
                ++trials;
                ++total;
                if (!sharp && guess.steps > 3600)
                    throw Limit{};
                auto plan = guess.solve();
                if (!(plan[k] + plan[k + 1] > cut - (sharp && (X.use_grid || Y.use_grid) ? 4.1 : 0.001)))
                    break;
                long long z0 = 0, den = 0;
                for (int r = 0; r < k; r++) {
                    if (!(plan[r] >= -0.001 && plan[r] <= 1.001))
                        throw Limit{};
                    w[r] = max(0, int(plan[r] * scale + 0.5));
                    den += w[r];
                    if (den > 2 * scale)
                        throw Limit{};
                    z0 += w[r] * game[r].p;
                }
                if (!den)
                    break;
                long long ax = f.query(w, a, sharp) + z0, by = g.query(w, b, sharp);
                best = max(best, (ax + by) * 100000 / den);
                if (ax + by > cut * den) {
                    if(ax+by-X.extra_cost-Y.extra_cost<=cut*den)++wonLP;
                    ++decisions;
                    ++dim[depth][1];
                    if (show)
                        cout << "proven " << total << " round " << cycle << " keep " << size() << "/"
                             << original << " best " << double(best) / 100000 << " support "
                             << count_if(w.begin(), w.end(), [](int v) { return v > 0; }) << " edges "
                             << X.edges.size() + Y.edges.size() << " prices "
                             << X.index.size() + Y.index.size() << " pivots " << guess.steps << endl;
                    return true;
                }
                if ((ax + by) * 100000 / den >= localbest - 150000) {
                    localbest = max(localbest, (ax + by) * 100000 / den);
                    int slack = int(cut * den - ax - by);
                    X.trim(f.fee, slack);
                    Y.trim(g.fee, slack);
                }
                bool left = plan[k] * den - ax > 0.00001, right = plan[k + 1] * den - by > 0.00001;
                if (!left && !right)
                    break;
                if (left)
                    offer(0, a);
                if (right)
                    offer(1, b);
            }
            steps += guess.steps;
            if (size() * 100 >= size0 * 98)
                break;
        }
        if (show)
            cout << "kept bound " << double(best) / 100000 << " pivots " << steps << " n " << total
                 << " keep " << size() << "/" << original << endl;
        if (size() * 10 < original * 9) {
            auto &r = law[depth];
            if (r.active) {
                for (auto &s : r.side)
                    s.clear();
                --enforcing;
            }
            X.record(r.side[0]);
            Y.record(r.side[1]);
            r.active = true;
            ++enforcing;
        }
        ++failed;
        ++dim[depth][2];
    } catch (const Empty &) {
        ++decisions;
        ++dim[depth][1];
        return true;
    } catch (const Limit &) {
        ++stopped;
        ++dim[depth][3];
        if (show)
            cout << "cut short" << endl;
    }
    return false;
}
void report() {
    cout << "actions " << calls << " proved " << decisions << " tried " << trials << " pivots "
         << pivots << " splits " << loaded << " fees " << costs << " failed " << failed
         << " interrupted " << stopped << endl;
    for (int d = 0; d <= 20; d++)
        if (dim[d][0])
            cout << "level " << d << " " << dim[d][0] << " " << dim[d][1] << " " << dim[d][2] << " "
                 << dim[d][3] << endl;
}
} // namespace median
// Add one constraint at a time. At each step take an exact best response
// to the previous choices on both sides, then choose a constraint doing
// well against the cumulative responses. The only rejection is from a
// direct sum of valid inequalities, using integer DP minima.
namespace duel {
using median::Oracle;
using median::Vector;
using profiles::value;
long long calls = 0, wins = 0, attempts = 0;
struct Mix {
    Oracle data;
    Vector price, selected;
    int width;
    Vector profile;
    Mix(const Form &f, const Vec &m, int n, bool left)
        : data(f, m, n, left), price(data.index.size()), width(2 * f.z), profile(width) {}
    int choose(int j, int weight) {
        for (int h = 0; h < int(price.size()); h++)
            price[h] += weight * data.prices[width * h + j];
        return data.optimize(price, selected);
    }
    void aggregate(int weight) {
        for (int h : selected) {
            auto p = data.prices.data() + width * h;
            for (int i = 0; i < width; i++)
                profile[i] += weight * p[i];
        }
    }
};
bool test(const Form &a, const Form &b, const Matrix &m, const Totals &x, int steps,
          bool show = false) {
    ++calls;
    assert(steps <= 256 && a.z <= 256 && b.z <= 256);
    try {
        Mix X(b, m.rows, a.m, true), Y(a, m.cols, b.m, false);
        int p = a.z, q = b.z;
        bool simple = a.mass == x.mass;
        unsigned rm = 0, cm = 0;
        for (int i = 0; i < a.m - 1; i++)
            for (int j = 0; j < b.m - 1; j++)
                if (x.H[i][j]) {
                    rm |= 1u << i;
                    cm |= 1u << j;
                }
        profiles::Representatives M(p, rm), N(q, cm);
        Vector P(M.count * N.count);
        for (int j = 0; j < N.count; j++) {
            List h{};
            for (int r = 0; r < a.m - 1; r++)
                h[r] = value(x.H[r], N.word[j], b.m - 1);
            int sums[D];
            all_values(h,a.m-1,sums);
            for (int i = 0; i < M.count; i++) {
                int v = abs(sums[M.word[i]]);
                assert(v <= cut);
                P[i * N.count + j] = v;
            }
        }
        int payoff = 0, total = 0;
        double best = 0;
        for (int t = 0; t < steps; t++) {
            ++attempts;
            int xi = 0, yi = 0, z = 0, score = -1;
            bool sum_only=false;
            int A[512], B[512];
            fill_n(A, 2 * M.count, -1);
            fill_n(B, 2 * N.count, -1);
            auto &f = X.profile, &g = Y.profile;
            auto collect = [](const auto &T, int q, const Vector &cost, int *res) {
                for (int i = 0; i < 2 * q; i++) {
                    int &v = res[T.member[i % q] + (i >= q ? T.count : 0)];
                    if (v < 0 || cost[v] < cost[i])
                        v = i;
                }
            };
            collect(M, p, g, A);
            collect(N, q, f, B);
            int cx = 0, cy = 0;
            if (!simple) {
                cx = int(max_element(f.begin(), f.begin() + q) - f.begin());
                cy = int(max_element(g.begin(), g.begin() + p) - g.begin());
                z=(cut ^ a.mass ^ b.mass)&1;
                score=f[cx]+g[cy]+max(1,total)*z;
                sum_only=true;
                xi = cx;
                yi = cy;
            }
            for (int i = 0; i < M.count; i++) {
                for (int j = 0; j < N.count; j++) {
                    int v = P[i * N.count + j];
                    int bonus = max(1, total) * v;
                    int m1 = f[B[j]] + g[A[i + (simple ? 0 : M.count)]] + bonus;
                    if (m1 > score) {
                        score = m1; sum_only=false;
                        xi = B[j];
                        yi = A[i + (simple ? 0 : M.count)];
                        z = v;
                    }
                    if (!simple) {
                        int m2 = f[B[j + N.count]] + g[A[i]] + bonus;
                        if (m2 > score) {
                            score = m2; sum_only=false;
                            xi = B[j + N.count];
                            yi = A[i];
                            z = v;
                        }
                    }
                }
            }
            // Check the selected inequality directly from the original signs.
            int row = yi % p, col = xi % q;
            if(sum_only){
                assert(yi<p && xi<q && z==((choose(n)^a.mass^b.mass)&1));
            } else {
                assert((yi < p || xi < q) && (yi >= p || xi >= q || simple));
                List direct{};
                for (int i = 0; i < a.m - 1; i++)
                    direct[i] = value(x.H[i], col, b.m - 1);
                assert(z == abs(value(direct, row, a.m - 1)));
            }
            int wt = t + 1;
            int l = X.choose(xi, wt), r = Y.choose(yi, wt);
            payoff += wt * z;
            total += wt;
            best = max(best, double(l + r + payoff) / total);
            if (l + r + payoff > cut * total) {
                if(l+r+payoff-X.data.extra_cost-Y.data.extra_cost<=cut*total)++median::wonDuel;
                if (show)
                    cout << "duel success " << (t + 1) << " " << best << " " << l + r + payoff << " / "
                         << total << endl;
                ++wins;
                return true;
            }
            X.aggregate(wt);
            Y.aggregate(wt);
        }
        if (show)
            cout << "duel failed " << best << endl;
    } catch (const median::Empty &) {
        ++wins;
        return true;
    } catch (const median::Limit &) {
    }
    return false;
}
} // namespace duel

constexpr int delay2 = 5500, maxd = 15;
long long nodes = 0;
long long energy() {
    return nodes + profiles::easy + 30 * profiles::hard + profiles::combinations / 55 +
           profiles::elements / 6;
}
constexpr int delay = 3000, effort = 116;
struct Won {
    int depth;
};
struct Frame {
    const Form &a, &b;
    const Matrix &v;
    const Totals &x;
    long long ready;
    bool basic = false;
    Frame(const Form &a, const Form &b, const Matrix &v, const Totals &x) : a(a), b(b), v(v), x(x) {
        int k = a.m + b.m;
        ready = energy() + delay * (k <= 10 ? 1 : k <= 12 ? 2 : 4);
    }
};
Frame *parents[21]{};
long long reportAt = 25000;
struct Cut {
    int depth;
};
long long returned = 0;
void revised(int root, int next) {
    if (!law[root].active)
        return;
    for (int d = root; d < next; d++) {
        auto &f = law[d];
        assert(f.parent > f.chosen && f.chosen > 0);
        if (!legal(d, f.left, f.parent, f.chosen)) {
            ++returned;
            throw Cut{d};
        }
    }
}
void inspect(int next, bool urgent = false) {
    long long now = energy();
    for (int i = 7; i <= 15; i++) {
        if (!parents[i] || (!urgent && now < parents[i]->ready))
            continue;
        Frame &f = *parents[i];
        auto &[a, b, v, x, stamp, basic] = f;

        if (!basic) {
            basic = true;
            stamp = now + delay2 * (i <= 10 ? 1 : i == 11 ? 2 : i == 12 ? 4 : i == 13 ? 6 : 9);
            if (median::attack(a, b, v, x, effort, false))
                throw Won{i};
            if (i > maxd)
                parents[i] = nullptr;
            revised(i, next);
            if (!urgent || i > maxd)
                continue;
        }
        parents[i] = nullptr;
        bool done = median::attack(a, b, v, x, 540, true);
        if (done)
            throw Won{i};
        revised(i, next);
    }
}
struct Hold {
    int d;
    Hold(Frame &f) : d(f.a.m + f.b.m) {
        assert(!parents[d]);
        int k = max(f.a.sizes[largest(f.a)], f.b.sizes[largest(f.b)]);
        if (d >= 7 && d <= 15 && k <= 16)
            parents[d] = &f;
    }
    ~Hold() {
        if (law[d].active) {
            law[d].active = false;
            --enforcing;
            for (auto &item : law[d].side)
                item.clear();
        }
        parents[d] = nullptr;
    }
};

// Split a largest block up to the small-block test, then refine
// only when needed. The transpose is handled by exchanging views.
// Every allocation to the two children is visited up to exchange.
void expand(const string &s, const string &t, const Matrix &m, bool refined = false) {
    Form &a = form(s), &b = form(t);
    if (baseA){
        if (a.m==2 && b.m==1 && a.sizes[0]!=baseA) return;
        if (a.m==2 && b.m==2) {
            assert(a.sizes[0]==baseA);
            if (baseB!=0 && b.sizes[0]!=baseB) return;
            if (baseT!=-1 && int(cell(m.rows[0],0))!=baseT) return;
            ++subroots;
            cout << "root " << a.sizes[0] << " " << b.sizes[0] << " " << cell(m.rows[0],0) << " visited " << nodes << endl;
        }
    }
    ++nodes;
    if ((nodes & 255)==0 && clock()-lastRun>18*CLOCKS_PER_SEC) {
        lastRun=clock();
        cout << "fast " << nodes << " time " << double(lastRun)/CLOCKS_PER_SEC
             <<" "<<s<<" "<<t<<" proved " << duel::wins << " of " << duel::calls
             <<" actions "<<median::calls<<" elements "<<profiles::elements;
        cout<<" table";
        for(int r=0;r<a.m;++r){
            cout<<" ";
            for(int j=0;j<b.m;++j)cout<<label(int(cell(m.rows[r],j)));
        }
        cout<<" cuts "<<returned<<" active "<<enforcing<<" grid "<<median::conditional<<"/"<<median::premium<<"/"<<median::gridfree<<"/"<<median::wonLP<<"/"<<median::wonDuel<<endl;
    }
    if ((nodes & 2047) == 0 || (a.m + b.m >= 11 && (nodes & 63) == 0)) {
        inspect(a.m + b.m);
        if (nodes >= reportAt) {
            reportAt = nodes + 50000;
            cout << "visited " << nodes << " passed " << survived << " seconds "
                 << double(clock()) / CLOCKS_PER_SEC << " moves " << liveMoves << " resets "
                 << listsCleared << " tables " << cache.size() << " memo " << computed << endl;
        }
    }
// A row and a column encode the same cell in two different words.
#ifdef CHECK_TABLES
    for (int j = 0; j < b.m; j++)
        assert(sz(m.cols[j]) == b.sizes[j]);
    for (int i = 0; i < a.m; i++) {
        assert(sz(m.rows[i]) == a.sizes[i]);
        for (int j = 0; j < b.m; j++)
            assert(cell(m.rows[i], j) == cell(m.cols[j], i));
    }
#endif
    // Exchange the trees so the smaller of the two short root children is first.
#ifndef BOTH_ORDERS
    if (a.m == 2 && b.m == 2 && a.sizes[0] > b.sizes[0])
        return;
#endif
#ifndef NO_CACHE
    if (samecase::covered(a, b, m))
        return;
#endif
    Totals A0, U0;
    if (grid42 && a.m * b.m == 42) {
        bool full = true;
        for (int i = 0; i < a.m; i++)
            for (int j = 0; j < b.m; j++)
                if (cell(m.rows[i], j) != 1)
                    full = false;
        if (full) {
            ++grids;
            return;
        }
    }
    if (!valid(a, b, m, A0, U0))
        return;
    survived++;
    int j0 = largest(a), j1 = largest(b);
    bool left = a.sizes[j0] >= b.sizes[j1];
    int i = left ? j0 : j1;
    int totalSize = left ? a.sizes[i] : b.sizes[i];
    // An early test may view the table in either orientation. The
    // other frontier can still contain large blocks.
    if (totalSize <= 9 && a.m + b.m >= 10)
        inspect(a.m + b.m);
    bool both = totalSize <= threshold;
    bool tried = false;
    int eq = a.m + b.m;
    // Smart-turtle: test an integer combination before expensive profile lists.
    // A failed test leaves the old exhaustive path in place.
    if (both && eq>=16 && duel::test(a,b,m,A0,72)) return;
    if(!both && eq>=13 && totalSize<=9 && duel::test(a,b,m,A0,eq>=16?80:eq==15?46:26)) return;
    profiles::attempt = (both && eq >= 12) ? 85000LL : 1000000000LL;
    if (!both) {
        if (!check(a, b, m, &A0.exact) || !check(b, a, Matrix{m.cols, m.rows}, &A0.exact))
            return;
    }
    if (both) {
        // Start with the longer frontier. On a work limit the opposite
        // direction can still exclude. Two limits retain the table.
        bool rev = b.m > a.m;
        for (int r = 0; r < 2; r++) {
            try {
                bool ok = rev ? profiles::feasible(b, a, Matrix{m.cols, m.rows}, false, &A0.exact)
                              : profiles::feasible(a, b, m, false, &A0.exact);
                if (!ok)
                    return;
                break;
            } catch (const profiles::Early &) {
                assert(!tried);
                tried = true;
                profiles::attempt = 1000000000LL;
                if (duel::test(a, b, m, A0, eq >= 16 ? 60 : 36))
                    return;
                --r;
                continue;
            } catch (const profiles::Full &) {
                profiles::skips++;
                rev = !rev;
            }
        }
        if (!refined)
            primary++;
        // Break a block containing a repeated cell. The priority affects
        // order and time only. Never discard a case on this basis.
        int weight = -1000;
        i = -1;
        for (int j = 0; j < a.m; j++) {
            int v = extra(m.rows[j]);
            if (!v || a.m >= B)
                continue;
            int w = v * 10 - 7 * a.sizes[j] - 2 * a.m;
            if (w > weight)
                weight = w, i = j, left = true;
        }
        for (int j = 0; j < b.m; j++) {
            int v = extra(m.cols[j]);
            if (!v || b.m >= B)
                continue;
            int w = v * 10 - 7 * b.sizes[j] - 2 * b.m;
            if (w > weight)
                weight = w, i = j, left = false;
        }
        refined = true;
        if (i >= 0)
            totalSize = left ? a.sizes[i] : b.sizes[i];
    }
    if (i >= 0 && (left ? a.m : b.m) == B && (left ? b.m : a.m) < B) {
        left = !left;
        i = left ? j0 : j1;
        totalSize = left ? a.sizes[i] : b.sizes[i];
        if (totalSize < 2)
            i = -1;
    }
    int p = left ? a.m : b.m, q = left ? b.m : a.m;
    // A table left unresolved for any reason invalidates the exclusion.
    if (i < 0 || p == B) {
        if (duel::test(a, b, m, A0, 256))
            return;
        inspect(a.m + b.m, true);
        ++hits;
        cout << "M " << s << " " << t;
        int R = 0;
        for (int k = 0; k < a.m; k++) {
            R += extra(m.rows[k]);
            cout << " ";
            for (int j = 0; j < b.m; j++)
                cout << label(cell(m.rows[k], j));
        }
        cout << " R " << R << endl;
        endshapes.emplace(s, t);
        return;
    }
    auto &f = left ? s : t;
    int at = atindex(f, i);
    auto &rows = left ? m.rows : m.cols;
    auto &cols = left ? m.cols : m.rows;
    Matrix child;
    auto &x = left ? child.rows : child.cols;
    auto &y = left ? child.cols : child.rows;
    Mask total = rows[i];
    assert(sz(total) == totalSize);
    for (int r = 0; r < p + 1; r++)
        if (r != i && r != i + 1)
            x[r] = rows[r - (r > i)];
    Mask mask = one(i) - 1;
    Vec tmp;
    for (int j = 0; j < q; j++)
        tmp[j] = (cols[j] & mask) + ((cols[j] & ~(one(i + 1) - 1)) << w);
    int depth = a.m + b.m;
    law[depth].left = left;
    law[depth].slot = i;
    auto emit = [&](Mask z) {
        if (!legal(depth, left, total, z))
            return;
        int first = sz(z);
        if (2 * first > totalSize) {
            first = totalSize - first;
            z = total - z;
        }
        x[i] = z;
        x[i + 1] = total - z;
        for (int j = 0; j < q; j++)
            y[j] = tmp[j] + one(i) * cell(z, j) + one(i + 1) * cell(total - z, j);
        string h =
            f.substr(0, at) + "(" + label(first) + label(totalSize - first) + ")" + f.substr(at + 1);
        law[depth].parent = total;
        law[depth].chosen = z;
        try {
            if (left)
                expand(h, t, child, refined);
            else
                expand(s, h, child, refined);
        } catch (const Cut &c) {
            if (c.depth != depth)
                throw;
        }
    };

    // In the split direction the opposite geometry does not change.
    // Subtract the old price and see how much is left for this split and
    // its two new blocks. Both comparisons are necessary. The first cost
    // is sorted, so once it is over budget we can stop scanning.
    auto &o = left ? b : a;
    auto &z = left ? A0 : U0;
    auto e = o.best(total);
    I limit = unit * cut - z.r + e.r;
    const Totals &other = left ? U0 : A0;
    int cap = cut - roundup(other.x, other.mass);
    cap -= (cap ^ z.mass) & 1;
    I budget = cut * unit - A0.paired;
    I mean = min({(cut - o.parity) * unit - z.h, budget - other.d, cap * unit}) - z.x + e.x;
    I disc = budget - other.x - z.d + e.d;
    I joint = 2 * budget - other.joint - z.joint + e.joint;

    Frame frame(a, b, m, A0);
    Hold keep(frame);
    try {
        auto options = moves(total, o);
        for (const auto &a : *options) {
            if (a.r > limit)
                break;
            if (a.mean <= mean && a.disc <= disc && a.joint <= joint)
                emit(a.child);
        }
    } catch (const Won &w) {
        if (w.depth != a.m + b.m)
            throw;
    }
}

int main(int argc, char **argv) {
    if (argc==6) {
        baseA=stoi(argv[3]); baseB=stoi(argv[4]); baseT=stoi(argv[5]);
        assert(baseA>0 && baseA<=stoi(argv[1])/2);
        assert(baseB==0 || (baseB>=baseA && baseB<=stoi(argv[1])/2));
        assert(baseT>=-1 && baseT<=baseA);
        argc=3;
    }
    if (argc != 3 && (argc != 4 || string(argv[3]) != "grid42")) {
        cerr << "Expected a leaf count and a score cutoff." << endl;
        return 2;
    }
    n = stoi(argv[1]);
    cut = stoi(argv[2]);
    grid42 = argc == 4;
    assert(!grid42 || (n == 42 && cut == 83));
    assert(n >= 3 && n <= 44 && threshold >= 2 && threshold <= 7 && cut >= 0 && cut <= 96);
    assert((choose(n) - cut) % 2 == 0);
    setup();

    Matrix m;
    m.rows[0] = m.cols[0] = n;
    expand(label(n), label(n), m, false);
    cout << "grid costs " << median::conditional << " " << median::premium << " " << median::gridfree << " " << median::wonLP << " " << median::wonDuel << endl;
    cout << "duels " << duel::calls << " won " << duel::wins << " steps " << duel::attempts << endl;
    cout << "repeats " << samecase::found << " of " << samecase::tried << endl;
    report();
    profiles::report();
    cout << "signatures " << cache.size() << " primary " << primary << " finals " << endshapes.size()
         << endl;
    for (auto &[x, y] : endshapes)
        cout << "group " << x << " " << y << endl;
    cout << "greedy " << profiles::easy << " exact " << profiles::hard << endl;
    median::report();
    cout << "screened " << screened << " passed " << allowed << " returned " << returned << endl;
    assert(enforcing == 0 && !law[20].active && nodes > 0);
    if (baseA) cout << "root-filter " << baseA << " " << baseB << " " << baseT << " subroots " << subroots << endl;
    if (hits) {
        cerr << "Unresolved tables: " << hits << endl;
        return 1;
    }
    cout << "resets " << listsCleared << endl;
    if (grid42) {
        cout << "n=42 cutoff=83 exceptions=0 apart from complete 6x7 grids, stopped at " << grids
             << endl;
        return 0;
    }
    if (baseA) {
        cout << "slice n=" << n << " cutoff=" << cut << " a=" << baseA << " b=" << baseB << " t=" << baseT << " exceptions=0" << endl;
        return 0;
    }
    cout << "n=" << n << " cutoff=" << cut << " exceptions=" << hits
         << " upper=" << (choose(n) - cut - 2) / 2 << endl;
}
```

#### `root_audit.py`

```python
# Audit of all possible root intersections (odd n).
from pathlib import Path
from math import gcd,comb
from functools import lru_cache
from itertools import product
import sys,json,hashlib,re
from collections import Counter
if not __debug__: raise RuntimeError('assertions required')
S=1<<44
@lru_cache(None)
def randomwalk(z,t):
    assert 0<=t<=44
    return sum(comb(t,j)*abs(z+2*j-t)for j in range(t+1))*(S>>t)
@lru_cache(None)
def forest(n):
    if n<2:return 0
    return min(forest(i)+forest(n-i)+randomwalk(0,n-gcd(i,n)) for i in range(1,n))
def direct(n,a,b,t):
    a0,a1,b0,b1=t,a-t,b-t,n-a-b+t
    assert min(a0,a1,b0,b1)>=0
    D=abs(n*t-a*b)
    px=a//2+(n-a)//2
    py=b//2+(n-b)//2
    x=n-gcd(a0,a1)-gcd(b0,b1)
    y=n-gcd(a0,b0)-gcd(a1,b1)
    J=sum(k//2 for k in [a0,a1,b0,b1])
    R=sum(comb(k,2) for k in [a0,a1,b0,b1])
    m=max(D+x+py,D+y+px,x+y,D+x+y-R,D+px+py-J)*S
    return max(m,forest(a)+forest(n-a)+randomwalk(D,y),forest(b)+forest(n-b)+randomwalk(D,x))
@lru_cache(None)
def binary(i,j):
    if i+j<2:return (0,0,0,0)
    best=[1000,1000,2000,1000*S]
    for u in range(i+1):
        for v in range(j+1):
            if (u,v)==(0,0) or (u,v)>(i-u,j-v):
                continue
            a,b,c,d=u,v,i-u,j-v
            x=abs(a*d-b*c)
            y=max(x-a*c-b*d,((a+b)*(c+d))%2)
            k=i+j-gcd(a,c)-gcd(b,d)
            price=(x,y,x+y,randomwalk(x,k))
            left,right=binary(a,b),binary(c,d)
            for l in range(4):best[l]=min(best[l],left[l]+right[l]+price[l])
    assert best[0]>=i+j-gcd(i,j)
    return tuple(best)
def stronger(n,a,b,t):
    D=abs(n*t-a*b)
    r=(t,a-t,b-t,n-a-b+t)
    h1,h2=[tuple(i+j for i,j in zip(binary(r[0],r[u]),binary(r[3],r[3-u]))) for u in (1,2)]
    return max(direct(n,a,b,t),
               h1[3]+randomwalk(D,n-gcd(r[0],r[2])-gcd(r[1],r[3])),
               h2[3]+randomwalk(D,n-gcd(r[0],r[1])-gcd(r[2],r[3])),
               (D+h1[0]+h2[1])*S,(D+h2[0]+h1[1])*S,
               D*S+(h1[2]+h2[2])*(S//2))
def audit(folder,n,s,exe=None,strict=True):
    assert n%2==1 and s%2==comb(n,2)%2
    expected={(a,b)for a in range(1,n//2+1)for b in range(a,n//2+1)}
    universe={(a,b,t) for a,b in expected for t in range(a+1)}
    simple={k for k in universe if direct(n,*k)<=s*S}
    viable={k for k in simple if stronger(n,*k)<=s*S}
    found=set()
    visited=set()
    fails=[]
    stats=Counter()
    digests=set()
    summary=[]
    for file in sorted(folder.glob('*.json')):
        raw=file.with_suffix('.log').read_bytes()
        err=file.with_suffix('.err').read_bytes().strip()
        info=json.loads(file.read_bytes())
        root=file.stem
        i,j,a,b,t=info['job']
        assert (n,s,t)==(i,j,-1) and (a,b) in expected-found
        found.add((a,b))
        assert file.stem=='%02d-%02d--1'%(a,b)
        assert info['digest']==hashlib.sha256(raw).hexdigest()
        digests.add(info['exe'])
        rows=raw.decode('ascii').splitlines()
        rootlines=[k for k in rows if k.startswith('root ')]
        allr=[tuple(map(int,l.split()[1:4])) for l in rootlines]
        assert all(r[:2]==(a,b) for r in allr)
        assert set(allr)<=universe-visited and len(set(allr))==len(allr)
        visited.update(allr)
        assert [l for l in rows if l.startswith('root-filter ')]==[f'root-filter {a} {b} -1 subroots {len(allr)}']
        assert [int(l.split()[1])for l in rows if l.startswith('states ')]==[info['states']]
        assert sum(int(l.split()[2])for l in rows if l.startswith('layer '))==info['states']
        assert not any('apart from' in l for l in rows)
        hits=[l for l in rows if l.startswith('M ')]
        assert info['hits']==len(hits)
        if hits:
            assert (info['final'],info['returncode'])==('retained',1)
            assert err==('Unresolved tables: %d'%len(hits)).encode('ascii')
            fails+=hits
        else:
            assert not err and (info['final'],info['returncode'])==('excluded',0)
            assert rows[-1]==f'slice n={n} cutoff={s} a={a} b={b} t=-1 exceptions=0'
        stats.update(states=info['states'],roots=len(allr),hits=len(hits))
        summary.append([a,b,[k[-1]for k in allr],info['states'],len(hits),info['digest']])
    assert len(digests)==1
    if exe:assert digests=={hashlib.sha256(Path(exe).read_bytes()).hexdigest()}
    missing={q for q in viable-visited if q[:2] in found}
    print(folder,'root pairs',len(found),'/',len(expected),'root classes',len(universe),'viable by inequality',len(viable),'unaccounted in finished pairs',len(missing),sorted(missing)[:15],'counts',dict(stats))
    if strict:
        assert not missing and found==expected
        record=dict(n=n,cutoff=s,exe=digests.pop(),runs=summary,counts=dict(stats),survivors=fails)
        Path(str(folder)+'-manifest.json').write_text(json.dumps(record,separators=(',',':'))+'\n',encoding='ascii')
    return fails
if __name__=='__main__':
    audit(Path(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4],len(sys.argv)<6)
```

#### `roots.py`

```python
"""One process at a time. Can also run just a pair, then combine with --audit."""
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions")
from root_audit import audit

def sha(data):
    return hashlib.sha256(data).hexdigest()

def main():
    exe=Path(sys.argv[1]).resolve()
    root=Path(sys.argv[2])
    root.mkdir(exist_ok=True)
    controls=[(a,b) for a in range(1,20) for b in range(a,20)]
    args=sys.argv[3:]
    if args!=['--audit']:
        batch=controls if not args else [tuple(map(int,args))]
        for a,b in batch:
            assert (a,b) in controls
            job=[39,81,a,b,-1]
            p=root/f'{a:02}-{b:02}--1'
            binary=sha(exe.read_bytes())
            run=subprocess.run([str(exe),*map(str,job)],capture_output=True)
            p.with_suffix('.log').write_bytes(run.stdout)
            p.with_suffix('.err').write_bytes(run.stderr)
            assert run.returncode==0 and not run.stderr.strip(), (a,b,run.returncode)
            lines=run.stdout.decode('ascii').splitlines()
            assert not any(x.startswith('M ') for x in lines)
            assert lines[-1]==f'slice n=39 cutoff=81 a={a} b={b} t=-1 exceptions=0'
            [states]=[int(x.split()[1]) for x in lines if x.startswith('states ')]
            assert sha(exe.read_bytes())==binary
            entry=dict(exe=binary,job=job,digest=sha(run.stdout),hits=0,
                       states=states,final='excluded',returncode=0)
            p.with_suffix('.json').write_text(json.dumps(entry),encoding='ascii')
            print(a,b,states,flush=True)
        if args:
            return
    assert audit(root,39,81,exe,strict=True)==[]
    print('All pairs excluded at cutoff 81')

if __name__=='__main__':
    main()
```

#### `grid25.py`

```python
"""Independent averaged determinant bound for all shapes. No external dependencies."""
from functools import lru_cache
from itertools import product
from math import comb
from collections import Counter
import json, sys
from pathlib import Path
S=1<<16
SIZES=[0,1]
TREE=[None,None]
SH={0:[0],1:[1]}
joins={}
def initialize(n):
    for k in range(2,n+1):
        if k in SH:continue
        SH[k]=[]
        for p in range(1,k//2+1):
            for a,b in product(SH[p],SH[k-p]):
                if a>b:continue
                joins[a,b]=len(TREE)
                SH[k].append(len(TREE));TREE.append((a,b));SIZES.append(k)
def join(a,b):
    if min(a,b)==0:return a+b
    return joins[min(a,b),max(a,b)]
@lru_cache(None)
def mean_price(coeff):
    if not coeff:return 0
    # Evaluate E abs(sum_i eps_i h_i) as an integer scaled by 2^16
    # by a walk on absolute values, with independent signs.
    if coeff[-1]*2>=sum(coeff):return coeff[-1]*S
    dist={0:S}
    for h in coeff:
        nxt={}
        for v,w in dist.items():
            assert w%2==0
            for x in (v+h,abs(v-h)):
                nxt[x]=nxt.get(x,0)+w//2
        dist=nxt
    return sum(v*w for v,w in dist.items())

def signature(a,b,c,d,u,v):
    D=abs(SIZES[a]*SIZES[d]-SIZES[b]*SIZES[c])
    return join(a,c),join(b,d),tuple(sorted(u+v+((D,)if D else ())))
@lru_cache(None)
def choices(t):
    if t==1:return {(1,0,()),(0,1,())}
    x,y=TREE[t]
    return {signature(a,b,c,d,u,v) for a,b,u in choices(x) for c,d,v in choices(y)}
def string(t):
    if t==1:return '.'
    u,v=TREE[t]
    return '('+string(u)+string(v)+')'
def minimum(n):
    initialize(n)
    A=[0,0]
    for k in range(2,n+1):
        trial=0
        for t in SH[k]:
            assert t==len(A)
            if k==n:
                l,r=TREE[t]
                P=(signature(a,b,c,d,u,v) for a,b,u in choices(l)for c,d,v in choices(r))
            else:P=choices(t)
            best=comb(k,2)*S
            for a,b,hs in P:
                if not a or not b or a>b:continue
                trial+=1
                if A[a]+A[b]<best:best=min(best,A[a]+A[b]+mean_price(hs))
            A.append(best)
        print(k,len(SH[k]),trial,'best',min(A[t]for t in SH[k])/S,'below',sum(A[t]<=18*S for t in SH[k]),flush=True)
    return A
if __name__=='__main__':
    n=int(sys.argv[1])
    A=minimum(n)
    D=sorted((A[t],t,string(t))for t in SH[n])
    print('smallest',D[:5])
    Path('mean%d-25.json'%n).write_text(json.dumps(D))
```

#### `finalGridWeights25.txt`

```text
1583 ((.(..))((.(..))(.((.(..))(.(..)))))) 1 2048 7491611648 134217776 46 1 7242 3 145 5 163671 8 82421 12 43906 17 1491 18 67508 19 66507 20 82421 25 31475 26 148125 34 35265 35 134837 37 109408 40 44213 41 242159 42 390011 44 161274 47 682601 51 178300 52 44213 53 345709 54 209612 57 2718 58 29841 60 98702 63 790532 66 17896 67 2160 69 80530 77 307363 78 171265 79 417295 89 360850 91 213235 92 181288 94 282993 96 607545 98 99875 101 68775 108 282590 115 85742 116 182073 120 395308 121 349095 126 88426
1585 ((.(..))((.(..))((..)(.((..)(..)))))) 0 2048 14498658216 268435424 26 1984 651587 1989 247907 1990 450441 1995 153683 1997 167116 1998 159506 1999 272910 2000 341080 2001 383536 2004 537065 2010 72015 2011 404690 2013 129485 2014 263761 2019 353978 2023 329845 2024 114646 2025 613261 2027 322533 2028 771869 2029 331130 2030 69367 2037 611912 2042 245536 2043 220569 2045 169179
1586 ((.(..))((.(..))((..)((..)(.(..)))))) 1 2048 14769575104 268435328 24 8 392522 9 434581 11 94147 13 291055 14 813107 15 71740 18 110082 19 398544 20 921250 25 348624 27 318651 32 250228 34 250228 35 250228 38 259073 39 607697 42 426119 44 284366 47 152089 54 403509 55 163793 58 607697 59 289046 62 250228
1587 ((.(..))((.(..))((.(..))(.(.(..)))))) 1 2048 7283417056 134217664 41 7 171183 17 93765 18 93765 19 64972 20 93765 21 64972 22 64972 24 51413 27 247090 29 247090 30 247090 31 657075 37 99249 38 99249 39 117070 40 200032 41 141171 45 213829 46 213829 48 449176 50 197918 56 365628 64 155189 66 314107 68 314107 75 213829 81 197918 83 141966 86 141966 89 126130 90 126130 92 126130 104 55487 106 141966 107 197918 115 386335 117 386335 118 245164 124 99249 126 314107 127 510268
1588 ((.(..))((.(..))((.(..))((..)(..))))) 1 2048 14628036544 268435424 24 3 267843 4 1471 5 263625 6 257292 7 258958 11 256221 13 264084 14 270416 15 257242 17 617208 21 84432 25 605800 28 616095 29 173617 32 791334 34 610875 35 164639 37 88386 40 789618 43 188126 49 160951 53 612133 57 185484 59 602757
1594 ((.(..))((.(.(..)))((.(..))(.(..))))) 1 2048 7420577312 134217728 42 5 14608 8 165480 9 62102 11 348680 12 9780 15 55843 16 107075 17 130661 18 66028 19 315682 21 166361 29 481399 31 173453 33 134901 36 74936 45 191755 52 88505 56 71113 57 346134 58 420294 59 275283 60 176017 62 180255 63 137959 65 156168 71 155441 73 190874 80 231852 83 104612 86 179048 87 414380 88 279367 94 385410 104 389533 107 71613 110 140957 111 404226 112 28198 113 239132 123 59521 125 458353 127 305619
1600 ((.(..))(((..)(..))((.(..))(.(..))))) 1 2048 15253234368 268435392 30 1 13446 9 404922 11 404922 13 630208 14 386994 15 256659 19 13446 21 404922 23 404922 28 386994 29 256659 31 630208 33 76336 40 62891 41 567166 42 62891 43 567166 44 58640 45 76336 46 508525 47 117201 51 76336 52 62891 53 567166 54 62891 55 567166 60 508525 61 117201 62 58640 63 76336
1604 ((.(..))((.((..)(..)))(.((..)(..))))) 0 2048 14559001800 268435456 22 1985 404626 1992 186866 1994 595987 1995 281662 2000 170086 2003 193808 2006 457657 2007 681320 2008 505352 2013 680409 2016 550469 2018 314433 2019 442927 2020 451237 2022 196626 2023 27410 2029 723012 2038 404715 2041 162013 2043 466957 2044 297023 2046 194013
1605 ((.(..))((.((..)(..)))((..)(.(..))))) 1 2048 15081597120 268435392 21 2 111289 6 520317 7 151833 12 867092 15 685980 16 804627 25 619234 26 351203 28 82728 32 260593 37 837915 42 327169 45 178420 46 253695 50 255749 51 835386 54 416594 56 242840 57 300854 59 85359 63 199729
1606 ((.(..))(((..)(.(..)))((..)(.(..))))) 1 2048 15015273280 268435424 21 1 231615 2 353444 3 546790 8 353444 10 205881 11 329701 14 454545 21 601560 22 393328 25 330668 28 393328 32 437250 39 330668 41 546790 47 404175 52 1071713 55 227936 58 454545 59 404175 61 227936 62 89115
1627 ((.(.(..)))(.((.(.(..)))(.(.(..)))))) 1 2048 3683847936 67108856 57 7 20828 19 5414 33 103721 45 83261 46 254680 54 102315 61 140141 63 170129 77 67740 83 56490 88 52475 89 86974 90 94939 96 66874 101 40119 107 251625 109 20592 110 15730 112 42652 122 121542 129 132483 131 242434 135 82390 138 183554 139 21176 140 148109 141 320558 147 171004 150 67128 162 68971 165 125939 168 75539 170 272931 176 273268 177 278828 181 166744 184 36803 186 153465 190 399348 191 93191 192 412637 193 4190 198 178200 203 48147 208 78029 214 62598 215 193233 220 347633 221 191835 225 9709 227 146941 228 254687 232 154195 235 818 239 316227 251 471827 255 405597
1628 ((.(.(..)))(.((.(.(..)))((..)(..))))) 0 2048 7251131616 134217712 46 1926 52758 1927 26701 1930 186531 1933 27839 1937 64716 1947 205482 1949 209702 1950 135594 1953 22405 1957 52499 1959 109435 1961 76659 1963 158320 1965 129075 1966 70597 1975 152580 1977 32299 1978 105725 1981 8063 1984 596617 1985 128126 1987 172636 1989 155536 1996 55140 1998 525785 1999 10859 2000 552027 2001 2344 2006 133691 2011 240514 2015 711827 2017 82299 2020 82650 2022 219206 2025 242776 2027 534137 2028 134168 2031 352081 2032 188710 2033 141120 2035 332076 2037 180032 2038 58401 2041 139072 2044 370115 2046 219682
1629 ((.(.(..)))(.(((..)(..))((..)(..))))) 0 2048 14502652944 268435392 23 1985 199516 1989 262812 1990 156647 1994 188295 1998 46186 2001 31648 2002 218657 2009 199516 2013 231164 2014 172471 2016 702783 2019 767975 2026 223080 2028 702783 2030 176251 2031 767975 2034 176251 2036 766937 2039 911077 2040 592616 2041 238261 2042 128778 2043 526927
1638 ((.(.(..)))((..)((..)((..)(.(..)))))) 0 2048 14498009208 268435424 33 1987 236116 1989 206076 1990 139514 1992 399572 1995 317044 1996 204660 1997 109224 1998 190438 1999 317600 2000 372050 2002 33996 2003 241130 2004 493438 2007 434650 2008 7262 2009 267026 2010 217052 2013 3371 2017 464124 2018 328115 2021 470179 2022 552224 2023 4060 2024 137939 2028 146133 2038 109169 2039 134586 2040 30796 2041 380207 2042 493694 2043 291000 2045 375147 2046 281015
1639 ((.(.(..)))((..)((.(..))(.(.(..)))))) 0 2048 7252510752 134217776 61 1921 43801 1923 121696 1925 87284 1927 206621 1929 114973 1930 176702 1931 128003 1933 317347 1934 401310 1939 31262 1947 1411 1951 247348 1952 200239 1956 230738 1960 15930 1964 119217 1969 143515 1970 197511 1973 367245 1974 466696 1975 10921 1976 144054 1977 126778 1979 8140 1980 223910 1981 23736 1983 46062 1985 104604 1986 53315 1988 209399 1989 57401 1990 88531 1996 163293 2000 329781 2002 73075 2005 319130 2006 317545 2009 100656 2010 117948 2012 129339 2013 152950 2014 90178 2017 15571 2019 143375 2022 64160 2023 198147 2024 114980 2025 208343 2026 213178 2027 49420 2028 46818 2029 198553 2030 128424 2031 24641 2035 109073 2038 1393 2039 53914 2042 2242 2043 142105 2045 10313 2047 154366
1640 ((.(.(..)))((..)((.(..))((..)(..))))) 1 2048 14767318784 268435456 25 5 304084 6 304084 8 2522 13 625462 14 625462 15 2522 16 290958 19 290958 21 453534 22 453534 24 288436 27 290958 28 132156 31 129634 33 15248 36 123336 37 667576 38 682824 40 358924 43 482260 51 304084 52 304084 56 469977 60 158007 63 627984
1644 ((.(.(..)))((.(..))((..)(.(.(..)))))) 0 2048 7256568576 134217696 65 1921 213856 1922 146994 1928 119378 1933 171298 1934 119620 1935 160920 1936 209927 1941 69399 1942 148149 1943 143742 1944 148210 1946 39790 1947 172852 1952 64121 1954 83447 1958 47961 1959 138142 1961 254724 1962 337053 1964 97562 1965 142074 1968 13495 1969 200842 1970 149216 1971 176913 1972 200930 1973 90017 1977 86517 1979 61051 1981 14804 1982 171299 1985 309683 1986 309683 1987 60072 1988 205997 1991 145925 1994 66862 1997 66862 2000 66862 2003 66862 2008 211565 2011 313306 2012 101741 2013 202374 2014 202374 2020 56449 2022 110200 2023 102994 2025 90548 2026 157410 2027 17638 2028 150661 2029 129877 2030 71354 2031 44936 2035 108186 2036 140578 2037 241859 2038 119771 2039 52030 2041 122096 2042 15444 2043 17027 2046 110200 2047 4877
1645 ((.(.(..)))((.(..))((..)((..)(..))))) 1 2048 14893158720 268435392 27 2 31567 5 317958 6 395070 7 187472 8 505430 9 108680 11 317958 18 701298 19 124981 23 338805 25 625195 28 463786 29 76103 33 473862 34 582542 37 108680 42 327661 45 582542 46 254881 49 359228 52 187472 53 67409 54 317958 59 187472 60 317958 62 108680 63 317958
1646 ((.(.(..)))((.(..))((.(..))(.(..))))) 0 2048 7259489616 134217680 58 1921 265262 1922 66928 1924 262770 1926 5056 1928 150569 1934 160649 1937 529723 1938 262124 1940 23027 1943 155475 1945 8919 1946 22324 1949 65820 1950 72445 1951 40639 1954 128409 1957 106954 1958 286909 1959 89280 1960 119808 1961 150297 1963 190892 1964 279980 1967 34271 1970 65626 1976 190266 1978 114409 1979 205712 1981 142490 1984 251843 1986 32648 1987 34003 1988 21151 1989 119969 1991 73208 1992 284532 1995 149972 1998 201897 1999 156123 2006 180874 2008 137226 2011 99823 2012 216043 2014 35714 2015 157306 2016 167187 2017 183724 2019 238856 2020 29725 2021 146390 2029 160567 2032 216246 2034 63166 2036 144576 2037 229486 2039 195510 2043 128467 2044 135340
1647 ((.(.(..)))((.(.(..)))(.(.(.(..)))))) 2 4096 1718959745760 32212251840 102 1 176089 2 503623 4 176089 5 1434400 6 751107 8 503623 9 751107 15 133001 16 514325 17 1236735 18 725761 20 1236735 21 330218 24 725761 26 831050 31 349630 37 97888 42 917842 47 659030 48 249046 65 162043 66 425971 68 162043 70 443166 72 425971 73 443166 74 319107 75 778668 78 778668 87 173016 93 173016 95 491744 97 313286 98 127977 99 988821 100 313286 101 106226 104 127977 106 406512 108 988821 111 2245955 114 588008 115 1070269 117 659508 119 1096940 120 588008 123 1063764 124 1070269 125 1096940 126 1063764 127 1442709 136 303553 142 170415 143 1489249 146 292571 152 292571 153 145567 155 499335 158 499335 161 79074 163 623547 165 929997 166 924003 167 721841 169 924003 170 1572848 171 287781 172 623547 173 721841 174 287781 179 695805 182 460426 183 1229070 185 460426 186 1141267 188 695805 189 1229070 191 1483570 203 895846 206 895846 219 79074 223 1201026 226 73626 227 1074441 232 73626 233 145567 234 484033 236 1074441 244 170415 246 1148877 249 1148877 250 1089125 253 303553 257 557875 387 590341 516 557875 652 590341 1183 1605519 1199 607792 1200 761691 1211 378037 1214 378037
1648 ((.(.(..)))((.(.(..)))(.((..)(..))))) 2 4096 433310558400 8053065600 46 0 148270 15 417366 21 214608 23 77418 24 138787 26 174328 31 292510 32 206674 35 417171 37 138215 39 2919 40 127754 43 242227 44 213824 46 111312 47 71420 48 131381 49 134577 51 39471 54 351550 56 213911 61 121338 62 85334 63 121940 66 197634 67 78475 68 215017 69 293031 72 169791 73 326280 74 178197 78 188375 81 354555 82 315356 83 111708 84 113062 85 5036 86 116999 90 199234 91 196637 92 361412 121 351702 349 42770 576 186305 589 75967 1135 116762
1649 ((.(.(..)))((.(.(..)))((..)(.(..))))) 2 4096 3446717398080 64424509440 61 0 996872 1 483367 2 61479 3 1146367 4 430094 12 1136357 15 3166808 17 1763080 18 2109014 19 277120 20 1810355 24 2179422 28 266323 31 950556 37 1468153 38 1641318 39 362848 41 1636475 42 1945888 45 313222 47 1020704 49 670335 50 3861 51 1417016 52 656916 53 272514 55 517366 58 294571 60 1439916 61 576551 63 2539562 65 1590394 71 1203963 72 272746 75 456100 78 441309 83 2869488 84 172131 85 1044732 86 1186041 87 1087661 89 1161945 91 541980 92 2825873 97 551204 98 1107668 101 1071596 114 1210577 123 1621335 125 243535 1091 501635 1093 762767 1097 1881323 1098 2771599 1100 552553 1105 366267 1106 32 1119 3582748 1131 175114 1136 415417 1145 1884701
1650 ((.(.(..)))(((..)(..))(.(.(.(..)))))) 2 4096 3466791064320 64424508480 61 0 3320663 3 478330 4 2808743 9 2086990 10 249399 13 2296966 14 873163 16 390494 17 81226 19 378912 20 423727 21 323619 23 132898 24 223333 29 294315 31 55915 33 521673 34 1769238 37 609709 38 1579139 41 135619 45 47583 48 184690 50 168962 51 1279872 52 386562 54 359062 55 858289 56 1113054 59 4394760 60 911183 63 4816344 70 1345822 73 1008977 75 1862174 77 445951 79 2052273 80 287296 81 1398466 87 2720747 88 1267421 89 1499812 97 1998232 98 1380989 99 1305480 101 2595679 106 1256191 107 736324 108 2457350 122 720977 125 1076650 126 348050 1091 841514 1103 178847 1106 905770 1110 747777 1113 80555 1137 1008033 1140 216906 1141 930595 1144 879573
1651 ((.(.(..)))(((..)(..))(.((..)(..))))) 1 2048 14500584640 268435424 37 0 158385 1 3412 3 338144 4 114354 5 244887 8 79993 10 225160 13 95895 15 185126 16 229886 17 124166 18 147079 19 104408 20 283427 22 24648 23 414432 25 339961 26 144988 27 181199 28 279882 29 27697 31 478916 33 340661 35 156615 36 267438 37 249626 38 341659 39 210741 40 279111 41 406754 42 345769 43 54205 44 276815 45 225580 46 342255 47 354040 61 311293
1652 ((.(.(..)))(((..)(..))((..)(.(..))))) 2 4096 858219275520 16106127360 28 1 133488 3 34468 8 130544 10 124137 11 625939 12 860488 15 188088 16 336765 17 111578 19 233986 20 85726 21 362618 22 251039 23 349193 27 366246 32 499920 35 30522 39 698397 41 369323 42 318209 45 334855 46 150254 47 237470 52 203002 1057 363645 1058 312531 1061 301577 1062 374600
1673 (((..)(..))(.((.(.(..)))(.(.(..)))))) 0 2048 7248345840 134217696 40 1935 55238 1938 98681 1940 190283 1941 47169 1943 103575 1945 45571 1946 102689 1948 83926 1949 192561 1964 139324 1965 112404 1966 88271 1971 131994 1973 113616 1974 244210 1978 7990 1979 86652 1985 556862 1986 238469 1988 148017 1995 205820 1996 267301 2001 236746 2006 481827 2008 377161 2014 8881 2015 752080 2016 584323 2021 33508 2023 487894 2025 207322 2026 189609 2027 3137 2032 138150 2035 193563 2039 168111 2040 22975 2044 269040 2045 422580 2046 551076
1674 (((..)(..))(.((.(.(..)))((..)(..))))) 0 2048 14497342104 268435456 36 1987 106927 1988 170336 1990 66506 1991 115101 1995 75673 1996 188035 1999 82585 2002 169648 2004 36110 2005 142108 2010 151237 2011 5175 2013 226711 2014 74173 2016 389581 2018 60559 2019 269058 2020 215749 2022 234609 2023 517528 2024 402808 2025 548442 2027 159308 2029 142228 2030 446714 2032 190212 2033 481033 2037 414471 2038 584322 2039 15181 2042 270030 2043 29425 2044 499553 2045 141504 2046 75498 2047 690470
1675 (((..)(..))(.(((..)(..))((..)(..))))) 0 2048 29016631560 536870848 28 2016 123773 2019 147003 2020 221854 2021 76172 2023 167449 2024 45748 2025 204311 2026 190067 2027 77138 2029 111681 2030 146547 2031 39380 2032 464228 2033 406843 2034 507036 2035 353952 2036 500191 2037 371608 2038 366781 2039 481108 2040 380783 2041 452060 2042 351551 2043 494620 2044 326427 2045 483918 2046 529355 2047 367023
1683 (((..)(..))((..)((..)(.((..)(..)))))) 0 2048 28997547696 536870976 25 2017 314297 2018 21255 2019 293042 2020 513661 2021 220618 2022 513661 2023 220618 2024 360153 2025 118280 2026 118280 2027 360153 2028 570144 2031 570144 2033 241873 2034 241873 2036 118280 2037 688423 2038 688423 2039 118280 2040 534915 2041 220618 2042 513661 2043 241873 2045 293042 2047 293042
1684 (((..)(..))((..)((..)((..)(.(..)))))) 1 2048 30080034432 536870976 21 0 65904 1 246822 2 274388 3 24555 5 665329 6 617825 7 202329 8 774121 10 226951 11 656096 13 344976 14 4550 15 90459 16 746555 19 1091531 20 259066 27 249833 28 935168 29 269838 30 22949 31 619364
1685 (((..)(..))((..)((.(..))(.(.(..)))))) 1 2048 15231999104 268435456 26 2 249647 5 235474 6 432774 7 14173 11 682421 14 249647 17 130681 20 366155 23 668248 24 366155 25 235474 26 432774 29 130681 32 420338 35 390955 36 257789 38 96002 43 353791 44 390955 45 29383 47 390955 50 249647 55 682421 56 432774 57 249647 62 249647
1686 (((..)(..))((..)((.(..))((..)(..))))) 1 2048 30060475776 536870976 17 0 31925 2 841889 3 841889 6 148433 8 174763 9 206687 12 206687 13 206687 14 693456 15 841889 16 381450 22 693456 23 1255263 24 932068 27 783634 28 90179 29 58254
1690 (((..)(..))((.(..))((..)(.(.(..)))))) 1 2048 15041282176 268435520 26 2 200622 5 70692 6 467952 7 192801 8 389741 9 126248 10 22656 11 192801 14 200622 17 461844 19 364815 20 338426 27 338426 28 127608 29 334236 31 364815 37 932068 38 233017 42 233017 43 932068 51 263493 52 126248 53 55556 54 486771 56 668574 63 263493
1691 (((..)(..))((.(..))((..)((..)(..))))) 1 2048 30053844480 536870976 18 0 466034 3 1072293 4 223530 5 2372 7 99907 8 412523 11 267554 13 412523 14 1237569 16 487379 18 216415 19 218787 22 946298 23 461290 25 466034 26 587286 29 708537 30 102278
1693 (((..)(..))((.(.(..)))(.(.(.(..)))))) 2 4096 3466791242880 64424511360 60 0 3491173 1 2638233 6 478330 10 1982636 11 2401320 13 1122562 16 377761 17 436460 18 167138 19 237707 22 366180 23 145631 24 223333 26 122796 27 171519 31 55915 34 554162 35 577221 36 1756505 37 1591871 42 103131 43 80072 48 120437 49 450814 52 181695 53 346329 54 1270946 55 867215 56 1177307 57 846930 62 4403687 63 4807417 66 404691 67 664336 68 1250967 69 1171505 75 515324 78 1995211 79 2159845 80 32777 81 990843 82 1346945 83 1307711 86 2302065 87 2876032 88 1208877 89 1364023 90 1374388 93 1888168 99 2705743 100 1265805 117 939604 1094 782971 1095 938116 1101 986374 1102 155146 1109 649133 1114 321163 1131 1004415 1139 952255
1694 (((..)(..))((.(.(..)))(.((..)(..))))) 1 2048 14499882880 268435520 35 2 147465 3 212281 6 205088 9 161418 10 132154 13 83791 14 156862 15 342377 16 20648 17 276868 18 324498 19 57180 20 134756 22 136073 23 459300 24 346566 25 324761 28 220977 30 173280 31 275925 33 467755 35 151554 38 44091 40 331233 42 261934 43 413671 45 384068 46 132521 47 65294 51 257726 56 300105 58 319050 59 551705 61 239455 63 276180
1695 (((..)(..))((.(.(..)))((..)(.(..))))) 2 4096 858219559680 16106131200 29 3 133488 7 34468 8 787870 9 203163 13 124137 14 260706 15 553321 16 319713 17 102779 18 128631 19 345565 20 17053 21 233986 22 583179 31 366246 32 72618 33 427302 39 103140 42 334855 43 369323 45 318209 47 203002 49 237470 51 150254 57 625779 1058 301577 1059 363645 1060 374600 1082 312531
1696 (((..)(..))(((..)(..))(.(.(.(..)))))) 1 2048 14499926784 268435488 35 0 385540 1 1369 2 1369 3 385540 8 57605 9 128478 10 128478 11 57605 13 305825 14 305825 16 67528 17 431035 18 431035 19 67528 21 13192 22 13192 24 57681 27 57681 28 483958 29 164941 30 164941 31 483958 32 393474 34 83760 35 393474 36 254350 37 271125 38 187366 39 254350 40 397016 41 484665 42 400905 43 397016 45 296522 46 380282
1697 (((..)(..))(((..)(..))(.((..)(..))))) 1 2048 29024583936 536870912 20 0 323311 3 323311 5 323311 6 323311 8 200977 9 524288 10 524288 11 200977 12 524288 13 200977 14 200977 15 524288 19 685943 23 362633 25 685943 26 685943 27 362633 29 362633 30 362633 31 685943
1698 (((..)(..))(((..)(..))((..)(.(..))))) 2 4096 1706997841920 32212254720 16 1 1048576 2 1048576 8 98304 12 425984 13 524288 14 524288 15 524288 20 1261568 21 212992 22 212992 23 1261568 1040 49152 1041 311296 1042 311296 1043 311296 2079 262144
1708 ((.(.(.(..))))(.((.(..))(.(.(..)))))) 0 2048 3623913684 67108832 72 1792 97805 1793 109119 1794 18514 1797 168014 1799 192397 1800 222755 1801 36931 1806 101021 1808 75937 1809 250406 1810 225948 1813 61492 1816 95610 1820 150562 1823 218119 1824 212489 1827 159746 1846 102530 1865 17556 1881 141441 1884 182528 1885 20466 1886 33235 1892 142609 1893 143918 1897 106384 1898 258373 1901 174820 1905 103804 1910 120484 1913 28158 1915 159591 1931 241407 1933 212543 1935 20159 1937 89618 1940 136768 1943 72950 1947 46724 1949 74094 1953 68623 1958 20769 1959 5041 1964 144539 1965 106114 1966 102506 1973 182488 1977 68712 1980 104576 1982 7063 1984 369956 1985 150774 1986 61091 1988 75892 1991 254142 1992 107347 1998 132689 2001 55122 2002 186144 2003 10272 2008 47666 2009 158840 2014 275591 2018 90301 2019 35259 2023 9115 2035 35748 2036 39803 2039 149356 2041 97016 2045 15488 2047 193536
1709 ((.(.(.(..))))(.((.(..))((..)(..))))) 0 2048 7248139608 134217744 54 1920 504464 1922 109382 1923 235170 1925 221791 1927 30714 1928 36347 1932 9169 1935 279110 1936 157284 1937 188116 1938 65780 1941 130166 1942 231766 1944 328499 1951 285421 1960 50190 1961 194663 1962 236748 1964 122266 1965 22727 1969 94752 1972 117077 1977 114644 1978 160960 1979 135744 1980 117828 1987 156674 1994 178206 1996 282051 2002 146974 2003 81388 2007 39176 2009 239880 2010 46796 2011 32933 2012 146123 2017 206699 2018 195358 2020 190102 2022 139816 2023 110467 2024 81692 2025 199232 2028 98814 2031 237001 2032 156984 2033 140677 2034 114615 2037 263202 2038 218724 2041 56062 2042 170793 2046 46571 2047 230821
1712 ((.(.(.(..))))((..)(.((..)(.(..)))))) 0 2048 7254294288 134217744 55 1925 94724 1930 24626 1934 134488 1935 29948 1936 68622 1937 248613 1939 200953 1941 272415 1942 444068 1943 4919 1944 293121 1945 67289 1946 17972 1952 142451 1953 99438 1954 261551 1956 137794 1958 1832 1960 3973 1961 404320 1962 219879 1964 14368 1965 318586 1966 182257 1967 206033 1975 75133 1979 65672 1980 149624 1985 56430 1988 175485 1990 107491 1994 225188 1995 228697 1996 298557 2000 146032 2002 66235 2003 249360 2008 200845 2009 144356 2010 59098 2013 321226 2018 164572 2019 152777 2021 189842 2028 96564 2031 268198 2033 153315 2034 126803 2035 46918 2036 234720 2037 78861 2042 65555 2045 7409 2046 253236 2047 86170
1713 ((.(.(.(..))))((..)((..)(.(.(..)))))) 0 2048 7265069652 134217680 62 1922 95837 1923 220717 1928 279152 1932 59026 1935 112024 1937 61044 1938 18585 1940 93969 1941 141112 1942 199095 1945 258980 1946 188937 1948 103211 1949 105594 1950 141146 1951 183254 1952 35667 1953 181580 1954 192875 1956 209715 1958 72619 1959 243714 1962 5715 1965 204693 1967 93596 1969 147547 1971 20490 1972 144399 1977 30038 1978 262473 1979 76508 1984 67135 1985 78215 1986 116822 1987 204710 1989 2236 1990 10990 1993 156545 1995 22147 1998 288329 2004 128665 2005 282944 2006 134519 2007 93099 2008 45127 2009 155539 2014 88048 2015 174632 2016 170832 2017 10002 2019 159612 2020 60648 2024 236217 2029 397250 2030 164212 2032 16225 2034 145700 2035 204557 2036 219584 2037 62575 2042 135298 2043 172879
1715 ((.(.(.(..))))((..)((.(..))(.(..))))) 1 2048 7250181408 134217744 38 1 227087 4 463803 11 44796 18 116385 19 397593 21 376443 27 99232 30 388005 33 19545 34 163623 36 75311 42 292942 45 110964 46 485684 50 39985 53 159288 56 5314 57 460875 58 38846 61 238635 64 416808 69 116207 72 106034 75 388907 77 232038 83 401687 85 204396 92 250255 97 97528 98 90929 108 28515 110 24960 111 392490 112 79000 117 172880 118 486558 120 447795 126 247266
1716 ((.(.(.(..))))((.(..))(.(.(.(..)))))) 2 4096 217460016000 4026530880 103 1 99710 2 119529 4 54647 5 100581 9 105897 10 154271 12 100032 13 70591 15 22935 25 12145 28 47541 29 72082 31 174015 32 63465 34 50612 35 89436 36 109510 37 42933 39 82428 40 131223 41 77878 42 65946 43 51770 44 133591 46 23620 49 64499 50 162201 52 49524 54 102392 55 60707 59 200275 60 31167 61 107596 62 16870 64 63581 69 35205 71 133716 74 118506 76 5131 80 109207 82 60777 101 34923 103 113160 105 13532 107 76872 108 76397 111 116976 116 139893 120 112343 121 134805 132 46674 135 34098 136 139121 140 66255 146 142000 147 143882 148 35412 149 79527 150 55902 153 155460 154 68828 157 58678 161 103361 162 65352 163 52963 165 28595 166 50556 169 59037 170 165463 172 31251 177 213965 180 63870 181 56808 189 10659 190 169413 192 91099 193 41979 195 75040 197 34259 199 51602 200 58385 202 8667 204 46404 209 37842 210 34346 211 19136 212 49063 215 17528 217 71494 219 70059 221 119566 222 237880 225 127973 228 14582 231 87978 235 112191 237 181511 238 322757 242 26617 243 18120 244 45271 245 31216 246 62268
1717 ((.(.(.(..))))((.(..))(.((..)(..))))) 2 4096 433437705600 8053065600 45 6 10503 10 58859 11 369878 13 329566 14 311282 17 292026 18 241943 19 31520 20 361952 22 98770 23 42778 28 71542 29 350404 30 150479 36 359196 37 151239 59 369878 61 270707 62 321784 65 102857 66 100870 67 220850 69 48440 72 310967 76 75666 77 153194 80 791 81 280380 85 160932 86 295273 89 56943 90 257941 94 32047 99 42835 102 89262 103 366038 104 388404 107 14617 109 130396 110 52756 115 32154 119 386876 120 287543 125 100638 126 205634
1718 ((.(.(.(..))))((.(..))((..)(.(..))))) 2 4096 3416267045760 64424506560 48 1 1930823 7 2532393 8 810544 11 1164016 12 3908556 14 143167 18 2610723 22 143167 23 1376163 24 981543 31 2590822 33 1988516 34 2131682 35 763811 37 2045556 43 1198939 46 2525658 54 2525658 61 2182694 68 2621669 71 2621669 74 998901 75 648103 76 547356 77 1114689 78 369215 82 998901 83 648103 84 547356 85 1114689 86 369215 88 908437 89 544682 90 187200 92 394985 93 759766 94 1382278 97 1892190 101 143167 106 3271131 111 1376163 112 810544 114 660409 115 1164016 116 2709617 121 2668069 123 1376528 127 705382
1719 ((.(.(.(..))))((.(.(..)))(.(.(..))))) 1 2048 3630196944 67108904 66 0 219729 6 423593 12 41072 21 6232 24 190605 31 38370 35 267660 40 88705 45 144112 51 10069 53 299476 56 108223 59 128553 63 183277 64 278764 69 39328 71 29929 75 269797 87 143389 88 275722 93 46163 101 56483 104 65782 105 188635 110 14428 112 30696 113 91630 114 103903 121 98154 124 151869 127 162832 128 189694 129 216952 131 112513 140 119359 144 7846 148 149253 151 71344 152 295606 155 205590 160 346452 162 24739 165 27709 171 34874 173 94939 174 204359 185 34188 187 160259 194 10748 197 220337 203 175092 214 140348 215 138406 220 72864 222 132018 226 149664 233 32746 237 75863 238 157543 241 191503 242 153274 244 145417 249 54422 250 4688 252 19055 255 21769
1720 ((.(.(.(..))))((.(.(..)))((..)(..)))) 1 2048 7335552448 134217760 56 1 127611 2 121080 3 153226 5 66136 7 39542 9 283782 10 169020 12 253459 17 80216 18 209602 20 255758 30 196787 31 234525 33 180518 37 248524 38 272905 40 193255 41 131402 42 227147 45 87215 48 211197 50 66771 53 38654 56 37353 59 145584 61 160029 67 110876 68 103959 69 129955 70 192029 72 278029 74 69753 75 4616 77 91784 80 275823 81 178438 86 11375 87 85196 88 48448 91 237568 93 199827 96 197994 98 53679 99 188755 100 45875 107 121354 108 249566 113 75303 114 126619 115 112711 116 221199 119 104068 120 141087 121 132276 126 199125 127 210025
1721 ((.(.(.(..))))(((..)(..))((..)(..)))) 1 2048 14773050624 268435392 36 0 69969 1 192718 4 282764 5 346137 6 183933 8 288782 11 183933 12 282764 13 276168 16 288782 19 369295 22 249590 23 113963 25 192718 26 253902 27 369295 30 249590 32 218813 34 253902 35 369295 38 65658 39 113963 41 192718 42 253902 43 185363 45 69969 46 249590 47 113963 49 192718 50 253902 52 282764 53 346137 56 288782 60 282764 61 346137 63 113963
1729 ((.((..)(..)))(.((..)(.((..)(..)))))) 0 2048 14511965328 268435488 32 1984 309400 1989 360365 1992 194111 1993 51901 1994 9857 1995 302491 1998 586430 2000 119121 2001 261106 2003 143647 2004 486210 2007 467263 2009 150920 2010 275316 2012 124898 2013 113105 2018 126946 2019 56846 2022 484754 2023 187371 2025 368821 2026 553859 2028 10535 2029 480200 2034 324151 2035 576719 2038 247754 2040 176604 2041 155977 2044 394420 2045 84164 2047 203347
1730 ((.((..)(..)))(.((..)((..)(.(..)))))) 0 2048 14502325176 268435360 37 1984 208860 1986 101711 1987 241759 1988 315635 1989 202843 1990 79705 1991 493026 1992 167259 1996 59677 1997 104937 2000 821 2004 66869 2006 121853 2007 92192 2008 734532 2010 177617 2011 523290 2012 54609 2013 449528 2016 402541 2017 87485 2018 16418 2019 63380 2021 54706 2023 175362 2024 71048 2026 145171 2027 383909 2029 423273 2030 421807 2033 550802 2034 59360 2035 212671 2037 179139 2038 672231 2042 167080 2046 105499
1731 ((.((..)(..)))(.((.(..))(.(.(..)))))) 0 2048 7248766104 134217712 57 1920 99943 1922 197481 1924 197269 1926 56681 1927 96199 1928 264103 1929 335084 1931 9787 1934 133015 1935 290339 1936 44218 1937 287294 1938 32549 1941 128306 1948 217680 1949 58240 1950 50662 1951 208952 1962 50273 1963 232784 1964 169698 1965 16794 1968 128346 1969 245120 1970 73966 1972 66423 1974 269024 1975 169242 1978 52483 1986 112329 1987 191994 1988 106137 1990 119808 1991 131530 1994 10896 1996 90379 1997 43106 2002 28517 2003 36185 2006 181881 2010 396914 2011 38321 2016 63999 2017 201220 2018 262658 2020 210228 2021 212333 2023 139109 2024 237250 2025 187936 2027 93656 2033 4985 2037 40563 2041 94090 2044 256708 2046 209619 2047 504301
1732 ((.((..)(..)))(.((.(..))((..)(..))))) 0 2048 14508695280 268435392 52 1984 338397 1985 243839 1986 165821 1987 137918 1988 159724 1989 84834 1990 10657 1991 205146 1992 412098 1993 322622 1995 217530 1996 118046 1997 89518 1998 283738 1999 199720 2001 6002 2003 58570 2004 131934 2005 221927 2006 222525 2007 100439 2008 80474 2009 982 2011 100608 2012 64166 2013 119921 2014 102112 2018 266043 2019 235035 2020 112440 2021 139194 2026 6654 2028 55228 2029 91719 2030 171034 2031 121404 2032 158901 2033 202663 2034 142220 2035 64374 2036 180593 2037 132268 2038 193502 2039 279186 2040 318267 2041 175674 2042 182832 2043 333756 2044 58247 2045 226300 2046 244883 2047 96921
1734 ((.((..)(..)))((..)(.(.((..)(..)))))) 0 2048 14505067800 268435360 38 1985 409653 1986 420986 1988 63993 1989 315150 1990 279381 1995 112612 1998 189479 2003 126292 2006 103726 2007 59739 2008 329070 2009 311852 2010 330135 2011 116960 2012 55889 2013 410213 2014 443459 2015 115719 2016 35293 2017 38496 2020 424988 2023 229839 2024 255818 2025 298024 2027 279243 2028 253273 2029 58281 2031 322882 2032 7248 2033 302088 2034 290502 2035 106353 2036 376461 2038 4482 2039 398801 2042 378602 2043 61886 2046 71737
1735 ((.((..)(..)))((..)(.((..)(.(..)))))) 0 2048 14497902288 268435328 44 1986 87613 1990 76445 1991 51137 1992 201345 1993 417062 1994 399067 1995 223208 1996 146586 1997 62288 1999 90401 2000 134135 2001 196849 2003 27541 2004 502405 2005 230942 2006 369320 2007 543720 2010 289798 2011 58096 2013 84834 2016 131533 2017 207469 2018 192426 2019 62599 2020 133232 2021 152691 2022 158907 2025 167152 2028 214207 2029 387227 2030 220367 2031 91268 2032 120710 2034 68610 2035 416732 2036 16206 2038 245688 2039 129305 2040 271947 2041 190602 2042 212528 2043 83021 2044 96083 2047 225302
1736 ((.((..)(..)))((..)((..)(.(.(..)))))) 1 2048 15233613120 268435392 46 0 344252 1 111430 4 97575 5 20867 6 31488 7 379299 9 46655 10 150388 11 103614 12 58924 13 294215 14 472781 15 152408 16 126484 17 110326 18 206458 19 323582 22 186166 25 135862 26 228917 27 178110 28 240638 29 193864 32 427703 33 76715 38 126280 39 266508 41 258722 42 290749 43 151544 46 202437 47 296494 48 90585 49 20744 50 173672 51 110614 52 180031 53 493983 54 179077 55 6662 56 8485 57 216001 58 115722 59 177393 60 302410 61 21772
1737 ((.((..)(..)))((..)((..)((..)(..))))) 1 2048 30917646720 536870912 28 0 535038 2 40773 3 535038 4 432118 5 98674 6 170187 7 381564 8 50554 9 432118 10 503631 13 486918 14 527691 16 300462 17 130275 18 356924 19 246761 20 225848 21 233195 22 409602 23 194084 24 180774 25 437064 26 248784 27 196107 28 178651 29 410882 30 196107 31 248784
1738 ((.((..)(..)))((..)((.(..))(.(..))))) 1 2048 14500866368 268435456 22 2 475921 3 194890 5 137719 6 340293 9 396294 11 569873 19 225389 22 210711 23 672336 25 63359 26 453264 32 480022 33 619568 38 341572 42 363578 44 245283 48 629470 51 623901 55 339789 59 549280 92 221698 157 234398
1739 ((.((..)(..)))((.(..))(.(.(.(..)))))) 2 4096 433396492800 8053059840 43 9 355253 10 290843 11 207167 14 64410 16 284541 17 268464 27 89270 28 385268 30 358972 31 320486 34 358972 42 5870 43 129391 44 389444 45 274334 48 77737 55 309392 56 24488 69 376673 70 270452 71 394622 72 308337 77 23159 81 62262 84 32161 85 248064 88 275014 90 64077 95 42330 98 51033 101 60934 104 177155 105 63687 109 177032 110 48587 111 145480 112 280907 115 75265 117 11767 118 164617 119 68394 122 424811 123 347482
1740 ((.((..)(..)))((.(..))(.((..)(..))))) 2 4096 867746891520 16106123520 39 1 526339 2 261119 3 214809 6 261119 8 526339 9 526339 10 307428 11 261119 14 214809 15 261119 24 307428 31 526339 34 37047 35 74095 36 733672 37 74095 38 67810 39 30763 43 37047 45 733672 46 104858 47 67810 48 37047 49 74095 50 343979 51 353241 52 67810 53 30763 54 75451 55 66189 57 37047 58 334717 59 343979 60 104858 61 67810 62 84713 63 75451 97 31093 168 105188
1741 ((.((..)(..)))((.(..))((..)(.(..))))) 2 4096 847096431360 16106127360 22 4 220556 5 828020 6 26343 7 26343 8 738536 10 293627 12 89484 14 728606 15 728606 20 293627 22 220556 34 100582 35 531648 38 770194 39 162730 42 252214 43 279784 57 490410 60 492630 61 582114 176 481532 177 50466
1742 ((.((..)(..)))((.(.(..)))(.(.(..))))) 1 2048 7314665696 134217728 54 0 218819 1 118892 2 26003 3 109897 4 226736 7 125272 9 80461 10 45987 11 12302 17 212314 18 1039 22 380057 24 186126 26 147923 27 14488 29 285369 32 62855 33 199229 34 41055 35 302770 37 50017 40 212891 44 73782 45 185242 46 35286 48 145670 49 91256 56 45908 62 247804 63 308758 66 143938 69 391444 70 31492 72 100036 74 144135 75 120060 76 102636 79 164168 80 274699 83 264295 87 86694 89 242982 92 206765 100 171139 102 294219 104 143297 105 289028 106 131897 111 65873 116 212495 117 269813 122 147053 123 141511 127 54731
1743 ((.((..)(..)))((.(.(..)))((..)(..)))) 1 2048 14912399552 268435456 39 0 98814 1 246048 5 124018 7 201411 8 379863 9 140647 10 327154 12 76350 14 113032 15 248692 16 265893 18 249489 19 35264 20 208448 21 239193 22 231881 23 283783 25 442540 29 118358 30 163427 33 219562 34 156302 35 255101 36 493971 38 314252 40 110381 43 193957 45 450517 46 44232 48 107628 49 163717 51 126649 53 197535 56 215537 58 233966 59 287144 60 381323 62 56759 63 185770
1744 ((.((..)(..)))(((..)(..))((..)(..)))) 1 2048 29748123648 536870912 18 0 411842 1 579476 5 579476 6 469100 8 167634 10 469100 11 469100 12 579476 15 469100 16 167634 18 469100 19 469100 20 579476 23 469100 24 411842 25 579476 29 579476 30 469100
1752 (((..)(.(..)))(.((..)(.((..)(..)))))) 0 2048 14496167172 268435488 40 1984 126309 1985 126615 1986 285161 1988 65271 1989 237215 1990 385988 1993 213705 1994 128933 1997 355840 2000 235351 2001 79461 2002 303564 2003 113328 2004 100237 2005 116164 2006 38633 2009 303063 2010 75829 2011 134891 2012 270094 2013 15442 2014 173424 2015 213091 2016 185377 2017 105091 2020 78946 2021 165928 2025 508372 2026 419398 2028 78450 2029 300185 2030 406937 2032 282807 2033 25608 2035 392953 2036 58748 2039 647943 2040 180539 2044 410203 2047 43515
1753 (((..)(.(..)))(.((..)((..)(.(..)))))) 1 2048 15221268864 268435584 36 0 275412 3 8355 5 395543 6 45829 9 494130 10 440618 15 178518 16 111693 17 243835 19 155576 20 5836 21 186152 22 256599 24 244482 26 243915 28 373087 31 534726 32 94839 33 147002 34 15150 35 208398 36 184206 37 381015 38 407106 39 41068 40 413249 44 1889 45 461979 49 445296 50 194438 52 468287 53 18485 54 10957 59 457918 62 92027 63 150997
1754 (((..)(.(..)))(.((.(..))(.(.(..)))))) 1 2048 7538590624 134217712 73 1 230965 2 149349 3 141065 6 86903 7 75664 8 233387 9 207987 12 96465 13 116270 15 37345 16 269649 17 91056 18 60766 19 226216 20 280338 24 56681 28 122883 29 14089 30 212899 31 267049 34 43796 37 146379 38 117941 42 84316 43 39516 45 215128 46 8172 50 23241 52 26084 53 121463 54 36339 57 97268 58 134407 60 97615 61 25610 69 85024 71 1181 74 100700 75 43075 76 25517 77 33653 78 139112 79 13054 82 11569 83 183753 84 120722 85 120503 86 44474 89 32683 91 108835 92 26819 93 126603 96 56206 97 198390 98 72856 100 63433 101 199274 102 351152 105 197719 106 227744 109 27126 110 38469 111 57212 112 214519 114 97854 115 153532 119 197869 120 175020 121 120192 123 83791 124 163402 126 50051 127 231218
1755 (((..)(.(..)))(.((.(..))((..)(..))))) 1 2048 14940822656 268435456 44 0 173557 1 228535 2 356324 3 151725 4 81417 5 404330 6 128293 7 37773 8 140282 9 323955 10 331044 11 49437 12 199428 13 189309 14 225151 15 68483 16 130597 17 26009 20 200423 23 178169 25 222028 28 169866 31 178169 32 79848 33 140494 35 178169 37 136686 40 72169 41 86028 42 157431 43 20739 44 132120 45 101577 48 93604 49 182819 50 428088 52 348105 53 67020 55 442319 57 466136 58 300520 60 190546 62 152001 63 417885
1756 (((..)(.(..)))((..)(.(.(.(.(..))))))) 0 2048 7247802288 134217696 55 1921 179336 1922 94601 1923 253091 1925 125580 1932 237167 1933 70269 1934 232077 1936 75283 1937 134562 1940 130679 1945 189477 1948 61150 1952 53095 1953 22301 1960 182588 1962 9110 1965 379013 1968 156234 1969 177913 1970 52326 1972 186195 1974 211726 1976 107223 1977 51413 1978 268326 1981 311566 1983 244620 1986 17608 1992 152807 1994 250125 1995 76239 1997 85686 1998 219567 2000 89278 2002 107970 2004 326646 2006 87115 2007 360961 2008 33291 2009 97344 2011 191768 2013 107426 2016 2813 2018 117013 2020 209861 2021 199658 2022 18251 2023 311451 2025 192585 2026 223029 2029 86874 2032 44575 2034 196077 2037 167442 2041 218225
1757 (((..)(.(..)))((..)(.(.((..)(..)))))) 0 2048 14502560244 268435360 43 1984 162807 1985 101719 1986 193584 1987 77728 1988 57752 1989 181181 1990 136613 1992 272979 1993 55956 1995 88789 1996 166598 1997 216511 1999 5665 2000 217946 2001 184995 2004 129147 2005 181446 2006 93974 2009 403504 2010 330128 2012 140861 2013 337242 2014 455946 2016 100960 2017 90966 2018 267073 2020 74335 2021 192821 2022 271716 2023 6906 2025 179818 2026 392027 2029 282015 2030 243561 2032 302374 2035 395466 2036 92936 2038 87069 2039 435426 2040 88186 2041 287790 2044 180484 2045 223605
1758 (((..)(.(..)))((..)(.((..)(.(..)))))) 1 2048 15169000064 268435552 45 0 238109 1 256568 4 229493 5 197920 7 69686 9 127387 10 165516 11 189460 12 210743 13 8139 16 51835 17 109568 18 233081 20 226339 21 301249 22 207726 23 256891 24 318716 25 329572 28 79200 29 256013 30 131096 32 218866 33 52158 34 99791 35 34044 36 48741 37 106750 41 75269 42 136402 43 388367 44 276859 45 83606 46 397601 47 230015 49 287299 50 257981 51 115284 52 228706 53 323159 54 140662 55 183711 56 178250 57 217489 58 113294
1759 (((..)(.(..)))((..)((..)(.(.(..)))))) 1 2048 15108142080 268435488 45 0 267053 1 120313 3 292912 4 269321 5 248343 6 90691 7 14250 8 201301 9 232396 10 146188 12 87662 13 65421 14 102275 15 142952 16 218029 17 13837 18 160606 19 74848 20 2829 21 196123 24 56600 25 267568 28 201921 29 350978 30 340580 31 29308 35 163482 36 261124 37 166511 40 265239 41 234702 42 41565 43 129060 44 182524 45 81509 46 172060 47 399376 49 210630 50 537573 53 358903 54 354358 55 108745 56 91775 57 244234 58 190934
1760 (((..)(.(..)))((..)((..)((..)(..))))) 1 2048 30660440832 536871168 27 0 579535 1 36736 2 210240 3 372587 4 35949 5 589264 6 272842 8 521016 9 104197 11 272842 12 577550 13 38721 15 582827 16 139247 17 283224 18 313176 19 198176 20 11169 21 712345 22 318875 23 120941 25 594809 26 536988 27 31534 28 200235 29 156124 30 577463
1761 (((..)(.(..)))((..)((.(..))(.(..))))) 2 4096 866950080000 16106131200 22 2 139831 6 317712 9 708669 10 317712 12 250491 13 362737 17 223857 18 775255 21 778109 25 69440 28 250491 33 638595 36 525715 40 525715 43 407128 49 296151 50 934745 55 407128 60 65318 63 321517 112 45659 179 26635
1762 (((..)(.(..)))((.(..))(.(.(.(..)))))) 2 4096 3416266951680 64424504640 48 3 1376163 5 981543 10 1988516 12 2525658 13 517384 14 143167 18 2131682 23 143167 26 763811 28 1164016 30 3908556 34 1376528 36 2469212 38 1164016 42 2045556 43 3271131 47 395179 54 2525658 56 2476779 57 1376163 62 810544 69 908437 70 810544 74 3823014 77 544682 79 2150684 81 998901 82 1787514 83 3271131 84 998901 85 187200 89 648103 92 648103 96 2621669 97 547356 100 547356 101 394985 102 1439344 105 1114689 108 1114689 109 759766 113 369215 116 369215 117 1382278 118 143167 120 2621669 122 55614 127 3296204
1763 (((..)(.(..)))((.(..))(.((..)(..))))) 2 4096 847096611840 16106131200 19 1 79992 4 386470 6 319970 10 728606 12 130108 14 319970 22 386470 26 582114 29 728606 35 910758 38 492484 43 111797 47 582114 48 582114 52 111797 56 50116 57 492484 60 860642 87 531998
1764 (((..)(.(..)))((.(..))((..)(.(..))))) 2 4096 836680800000 16106131200 26 0 238612 1 338487 3 257590 4 630664 6 257590 7 240167 8 338487 11 497757 13 328513 14 497757 34 315948 37 356234 41 329744 44 356234 45 774130 48 315948 51 200916 55 294509 58 458506 62 36919 66 240167 114 321000 265 328513 289 35494 296 35494 306 363230
1765 (((..)(.(..)))((.(.(..)))(.(.(..))))) 1 2048 7317237152 134217680 61 3 290806 4 143196 6 51885 8 124608 9 207351 10 194150 15 32194 17 198136 18 225244 21 131023 27 34451 28 231564 29 144726 32 29656 33 202563 36 115190 39 129050 40 161079 41 22046 44 197734 47 26595 51 205222 52 199609 53 128761 54 52193 55 65538 56 14233 59 143737 61 69519 62 421300 66 65571 68 65219 69 193502 70 195448 75 97773 78 252072 79 151867 80 195174 84 118191 85 128904 87 131495 88 172967 89 273865 90 67481 94 26914 95 85904 96 176481 98 213867 101 257488 102 23449 105 264704 106 81777 107 38037 108 41610 109 122456 111 53766 114 243898 116 32986 120 188972 121 90763 127 142645
1766 (((..)(.(..)))((.(.(..)))((..)(..)))) 1 2048 14526239360 268435456 27 2 317149 3 155165 7 230320 9 727977 10 229434 12 235714 13 201393 15 155165 16 155165 19 385485 20 732138 21 80549 22 195709 25 80549 26 195709 28 116683 33 437107 37 727977 38 229434 43 230320 46 317149 48 197232 50 350874 56 732138 61 235714 62 350874 63 385485
1767 (((..)(.(..)))(((..)(..))((..)(..)))) 1 2048 29200173312 536870912 17 1 96792 2 389087 3 298537 4 770300 7 590832 8 770300 11 590832 14 687624 17 721904 18 298537 19 292295 21 48396 22 687624 25 48396 26 687624 29 818696 31 590832
1768 ((.(.(.(.(..)))))(.(.(.(.(.(..))))))) 0 2048 1816280784 33554436 80 1545 78488 1554 105879 1559 225680 1584 198716 1587 149323 1604 59747 1608 105757 1618 91625 1629 86052 1636 268395 1641 150787 1651 27131 1658 129064 1659 18622 1661 25973 1662 68161 1668 97314 1672 195023 1699 226668 1716 6714 1722 2365 1724 244192 1725 49186 1729 18644 1731 148804 1743 184452 1748 38352 1755 101027 1762 54047 1767 2838 1773 73185 1777 39100 1782 175794 1786 97866 1789 123171 1793 253680 1796 82319 1819 14613 1821 218836 1834 109130 1838 151179 1854 77896 1862 188040 1875 94112 1876 124180 1878 38735 1895 100010 1898 167721 1899 58251 1901 18712 1902 25830 1909 44959 1913 202594 1916 49373 1917 62601 1919 40945 1923 129358 1929 59285 1946 166795 1950 59864 1953 270829 1958 158915 1965 35307 1978 9685 1981 120511 1982 84564 1983 86842 1993 156452 1997 14588 1999 103567 2000 70339 2004 191193 2007 87222 2013 180885 2023 169459 2024 16336 2026 126840 2030 222942 2033 68219 2046 6754
1769 ((.(.(.(.(..)))))(.(.(.((..)(..)))))) 0 2048 3626678700 67108856 60 1797 26102 1801 186205 1802 99973 1808 69954 1812 252983 1819 31912 1829 173002 1832 24803 1835 42363 1842 271468 1843 124785 1844 153100 1847 79317 1849 151907 1853 35851 1854 7019 1859 376027 1861 46404 1867 179305 1868 56631 1876 184611 1881 60929 1886 51505 1890 112756 1892 170274 1900 168473 1902 30348 1903 145956 1909 6919 1913 197955 1915 13058 1917 55390 1918 125575 1920 229844 1925 31516 1927 182751 1928 121465 1930 125070 1939 186320 1956 164665 1961 300266 1966 266827 1970 165686 1983 310569 1992 91472 1994 148133 1999 187471 2005 226701 2007 138988 2008 211790 2013 172873 2017 152323 2023 129609 2027 17731 2029 156444 2033 172378 2034 292671 2041 87274 2042 44501 2046 360409
1770 ((.(.(.(.(..)))))(.(.((..)(.(..)))))) 0 2048 3625881480 67108832 70 1792 187304 1793 99899 1795 178947 1797 89066 1800 102881 1802 90970 1806 16207 1808 106367 1814 140319 1820 8714 1846 201214 1847 63932 1848 270353 1849 24387 1854 15810 1858 6615 1859 50943 1862 80993 1870 719 1872 107187 1873 87738 1877 74325 1883 172083 1884 100326 1885 110956 1886 34580 1892 223575 1898 145714 1901 337025 1903 29446 1907 286379 1909 42311 1910 88771 1914 73528 1920 67352 1921 125062 1923 105521 1933 73642 1935 214715 1940 56786 1948 166996 1951 63863 1955 165827 1958 182900 1965 37462 1967 85741 1968 157388 1973 286356 1977 177349 1979 118654 1982 10453 1986 10736 1989 59088 1995 204989 1996 168984 2003 221393 2006 156700 2008 138832 2014 140715 2015 243062 2017 44779 2018 123137 2022 85292 2023 98015 2024 202738 2026 30422 2029 189940 2036 221490 2042 249267 2045 53374
1771 ((.(.(.(.(..)))))(.((..)(.(.(..)))))) 0 2048 3637873476 67108848 90 1792 7225 1794 30763 1799 139909 1808 18382 1809 223419 1812 143382 1814 80179 1815 62279 1817 60681 1818 150937 1819 68081 1826 171608 1828 170373 1831 6568 1832 75387 1834 50505 1836 132748 1843 38925 1844 110417 1846 38031 1849 198039 1851 29834 1856 343537 1859 47056 1869 64754 1870 18407 1875 78228 1877 43797 1884 20144 1886 190645 1891 62535 1893 137663 1898 71298 1899 108332 1901 84534 1902 74963 1905 61397 1906 113598 1916 49089 1917 59976 1921 43178 1927 71570 1930 163281 1932 134480 1941 77065 1944 48344 1947 113893 1951 99277 1955 84631 1958 163120 1959 161839 1960 80581 1961 172698 1962 54706 1964 12337 1966 5052 1969 39517 1970 76869 1971 5535 1972 68703 1973 107347 1978 79771 1980 188881 1985 86532 1986 114280 1988 71940 1989 41346 1993 65612 1997 172566 2000 121478 2002 139334 2005 101667 2006 98233 2011 157235 2012 77253 2013 93381 2014 58775 2016 82607 2019 83284 2021 57130 2022 32151 2029 24773 2030 168726 2031 71709 2034 46537 2039 203866 2041 173479 2042 157277 2045 81016 2046 116119
1772 ((.(.(.(.(..)))))(.((..)((..)(..))))) 0 2048 7248105924 134217776 71 1921 112208 1922 138275 1925 159564 1926 172060 1928 60151 1929 33203 1938 74321 1939 180300 1940 193764 1941 90676 1942 42577 1944 361585 1945 87783 1947 122157 1952 127068 1953 236884 1955 49069 1956 108982 1959 53370 1962 140944 1965 191223 1968 79676 1971 205661 1972 57932 1974 144745 1978 120287 1981 147058 1982 57390 1983 143805 1984 110342 1986 109563 1987 17631 1989 135770 1990 16242 1991 98965 1992 77342 1993 134296 1995 185944 1996 100975 1997 159070 2002 132201 2005 151316 2006 161786 2007 155431 2008 27582 2009 130052 2010 11368 2011 113864 2012 171019 2014 56431 2016 3055 2017 52625 2019 175937 2020 82038 2021 16314 2022 91066 2026 203524 2028 129552 2030 136485 2031 278640 2032 237961 2033 84701 2035 65643 2037 159613 2038 117840 2039 76239 2041 82680 2042 152297 2043 109260 2044 175232 2047 8001
1773 ((.(.(.(.(..)))))(.((.(..))(.(..))))) 0 2048 3623910804 67108832 108 1795 108559 1796 11398 1797 107358 1798 77397 1804 93947 1812 143566 1814 55697 1816 62731 1817 62437 1818 24375 1820 41100 1822 2472 1823 1706 1824 23098 1826 76984 1827 199856 1829 36869 1832 36189 1833 144211 1834 61333 1836 51512 1843 44908 1845 60704 1850 155596 1851 32700 1853 61377 1862 30014 1865 122023 1866 91392 1867 72967 1868 49904 1872 62346 1873 61656 1875 204175 1877 107885 1881 36321 1882 37525 1887 41918 1892 182750 1893 46779 1894 62959 1904 164637 1906 121177 1907 8807 1913 45213 1916 112068 1919 189595 1921 225295 1924 2115 1927 24530 1932 150845 1934 11843 1937 4188 1938 97619 1943 181552 1946 121814 1951 116172 1953 51974 1954 99363 1956 25204 1960 7780 1962 96276 1963 24802 1964 14419 1965 110656 1966 23971 1968 27827 1972 80325 1973 44183 1974 126122 1975 188695 1977 175984 1978 63923 1979 85344 1980 185709 1983 35094 1984 73572 1986 163329 1987 17704 1988 171132 1991 78801 1994 164517 1995 25907 1997 118056 1999 18989 2000 84010 2001 39199 2006 24511 2009 28217 2011 90348 2012 86443 2013 88158 2014 67879 2016 42776 2022 3193 2023 205071 2024 10584 2025 78735 2027 60843 2029 162 2030 85445 2031 84170 2032 81634 2033 101496 2040 12373 2045 84860 2046 133014 2047 29661
1774 ((.(.(.(.(..)))))((..)(.(.(.(..)))))) 0 2048 3627247212 67108880 136 1795 2483 1796 42975 1798 43199 1799 15578 1800 53977 1803 14844 1806 13461 1807 129208 1809 86603 1810 75717 1811 44159 1812 31595 1814 29872 1815 27354 1816 114953 1819 30735 1820 58995 1822 49319 1825 112587 1826 116383 1828 53510 1830 21323 1832 94394 1833 4024 1836 22609 1838 53061 1841 40141 1842 51007 1844 75793 1847 100979 1848 10883 1849 56684 1851 53739 1853 93909 1854 28803 1857 145527 1858 39832 1860 81904 1861 40108 1862 64172 1864 31761 1865 31548 1866 47686 1867 15380 1868 91811 1870 11295 1873 51609 1874 120195 1879 64207 1881 47034 1882 30082 1883 14429 1885 81396 1886 12075 1889 13202 1891 112380 1893 56325 1894 53482 1895 31157 1896 58468 1899 85284 1900 39732 1901 103261 1904 61719 1905 48184 1907 9066 1909 49477 1910 102334 1913 29399 1914 74775 1915 85697 1917 77123 1918 161967 1923 32435 1924 73470 1925 29839 1926 53569 1927 9974 1928 111454 1929 12048 1930 68148 1939 99144 1940 88435 1943 67053 1945 80613 1947 35876 1949 62879 1953 27595 1954 34562 1955 104410 1956 29501 1957 85481 1958 16858 1959 22358 1960 68589 1963 100184 1965 104946 1969 89880 1970 89782 1972 98000 1973 58796 1976 64000 1977 32991 1978 66184 1980 19117 1981 27693 1982 119968 1985 85920 1986 2828 1989 49493 1990 76262 1994 29395 1995 113270 2000 107841 2001 5169 2002 52931 2004 24893 2005 6459 2006 21922 2007 167661 2008 48622 2010 75531 2011 50687 2013 201051 2014 127961 2016 93709 2018 54047 2023 148988 2024 10523 2025 61206 2026 64882 2028 37331 2029 115523 2030 153790 2036 88502 2043 96442
1775 ((.(.(.(.(..)))))((..)(.((..)(..))))) 1 2048 7619285760 134217792 94 1 139367 2 96855 4 77797 6 32087 7 78870 8 50609 10 15750 11 112041 12 27956 13 106420 15 43364 16 162785 17 53089 18 1962 19 18035 20 3303 22 122217 23 83355 24 39517 26 123236 27 43890 28 119821 29 58621 33 91275 34 155159 35 124368 36 175596 37 59250 38 62296 39 19905 40 67838 41 137324 42 109128 44 101001 45 31789 46 141789 47 39319 49 125411 50 184997 51 60745 52 11251 53 187445 54 98229 56 38789 57 139857 58 63309 59 44091 60 57745 61 68588 62 86699 63 100165 65 80879 66 210141 67 4375 68 140401 69 105520 71 90509 72 166111 73 75297 75 104044 76 44814 77 24844 81 93800 82 62484 83 90745 84 178600 85 3669 87 153809 88 223401 91 121699 92 48264 93 41415 96 25958 97 99905 98 51893 100 83194 103 155802 105 22138 107 207311 108 152489 109 10860 110 57948 111 182721 112 93774 113 132348 116 1342 117 32324 118 160340 119 45341 122 193698 123 36102 125 183473 126 196024 127 4501
1776 ((.(.(.(.(..)))))((..)((..)(.(..))))) 1 2048 114368 2048 128 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1 64 1 65 1 66 1 67 1 68 1 69 1 70 1 71 1 72 1 73 1 74 1 75 1 76 1 77 1 78 1 79 1 80 1 81 1 82 1 83 1 84 1 85 1 86 1 87 1 88 1 89 1 90 1 91 1 92 1 93 1 94 1 95 1 96 1 97 1 98 1 99 1 100 1 101 1 102 1 103 1 104 1 105 1 106 1 107 1 108 1 109 1 110 1 111 1 112 1 113 1 114 1 115 1 116 1 117 1 118 1 119 1 120 1 121 1 122 1 123 1 124 1 125 1 126 1 127 1
1777 ((.(.(.(.(..)))))((.(..))(.(.(..))))) 1 2048 111840 2048 256 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1 64 1 65 1 66 1 67 1 68 1 69 1 70 1 71 1 72 1 73 1 74 1 75 1 76 1 77 1 78 1 79 1 80 1 81 1 82 1 83 1 84 1 85 1 86 1 87 1 88 1 89 1 90 1 91 1 92 1 93 1 94 1 95 1 96 1 97 1 98 1 99 1 100 1 101 1 102 1 103 1 104 1 105 1 106 1 107 1 108 1 109 1 110 1 111 1 112 1 113 1 114 1 115 1 116 1 117 1 118 1 119 1 120 1 121 1 122 1 123 1 124 1 125 1 126 1 127 1 128 1 129 1 130 1 131 1 132 1 133 1 134 1 135 1 136 1 137 1 138 1 139 1 140 1 141 1 142 1 143 1 144 1 145 1 146 1 147 1 148 1 149 1 150 1 151 1 152 1 153 1 154 1 155 1 156 1 157 1 158 1 159 1 160 1 161 1 162 1 163 1 164 1 165 1 166 1 167 1 168 1 169 1 170 1 171 1 172 1 173 1 174 1 175 1 176 1 177 1 178 1 179 1 180 1 181 1 182 1 183 1 184 1 185 1 186 1 187 1 188 1 189 1 190 1 191 1 192 1 193 1 194 1 195 1 196 1 197 1 198 1 199 1 200 1 201 1 202 1 203 1 204 1 205 1 206 1 207 1 208 1 209 1 210 1 211 1 212 1 213 1 214 1 215 1 216 1 217 1 218 1 219 1 220 1 221 1 222 1 223 1 224 1 225 1 226 1 227 1 228 1 229 1 230 1 231 1 232 1 233 1 234 1 235 1 236 1 237 1 238 1 239 1 240 1 241 1 242 1 243 1 244 1 245 1 246 1 247 1 248 1 249 1 250 1 251 1 252 1 253 1 254 1 255 1
1778 ((.(.(.(.(..)))))((.(..))((..)(..)))) 1 2048 114560 2048 128 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1 64 1 65 1 66 1 67 1 68 1 69 1 70 1 71 1 72 1 73 1 74 1 75 1 76 1 77 1 78 1 79 1 80 1 81 1 82 1 83 1 84 1 85 1 86 1 87 1 88 1 89 1 90 1 91 1 92 1 93 1 94 1 95 1 96 1 97 1 98 1 99 1 100 1 101 1 102 1 103 1 104 1 105 1 106 1 107 1 108 1 109 1 110 1 111 1 112 1 113 1 114 1 115 1 116 1 117 1 118 1 119 1 120 1 121 1 122 1 123 1 124 1 125 1 126 1 127 1
1779 ((.(.((..)(..))))(.(.(.(.(.(..))))))) 0 2048 3625777440 67108864 52 1796 180438 1803 229284 1813 230559 1816 314038 1824 83268 1827 334061 1833 8367 1836 256370 1846 88642 1849 16355 1859 145070 1861 142314 1872 205533 1881 40223 1882 209184 1887 22434 1895 77655 1897 303873 1904 203899 1910 73038 1917 242505 1918 44410 1919 307393 1920 253994 1927 90202 1928 1564 1939 418188 1942 45591 1949 119776 1956 155004 1967 265627 1972 222709 1976 220019 1977 49214 1979 235998 1981 58387 1982 96255 1988 110880 1991 3847 1995 156412 1998 384181 2003 55617 2006 81183 2010 100787 2013 404959 2016 116461 2017 220451 2018 116773 2022 133532 2029 91792 2035 63133 2038 357159
1780 ((.(.((..)(..))))(.(.(.((..)(..)))))) 0 2048 7260203436 134217744 46 1925 13738 1928 408296 1931 285189 1939 161241 1941 160587 1945 188900 1948 388423 1955 159787 1957 146157 1960 253757 1965 137741 1966 264475 1969 82208 1970 325330 1972 277115 1973 159249 1975 34967 1978 145219 1983 157007 1985 485000 1990 168853 1994 22866 1999 211124 2000 307329 2004 161543 2007 110336 2008 87537 2010 101130 2014 274709 2015 119248 2018 244957 2020 154993 2021 33393 2022 152835 2026 62102 2027 86213 2029 427601 2034 243517 2037 58681 2038 51129 2040 222146 2041 103162 2043 208330 2044 64793 2045 205941 2047 269755
1781 ((.(.((..)(..))))(.(.((..)(.(..)))))) 1 2048 7665927680 134217776 57 0 161893 1 164262 3 2641 5 218616 7 26556 8 285697 15 97054 19 36668 20 237726 25 194282 26 201336 27 53590 28 40238 34 61872 40 54750 43 288833 44 344331 45 142725 48 176171 50 209869 51 18102 54 310842 55 77245 57 205392 62 79677 63 94548 64 46901 65 157240 66 315618 68 58376 69 54759 71 99514 77 11258 78 205343 80 20551 83 34347 84 47588 87 33804 88 225844 89 256526 91 73420 94 117951 95 303615 96 100970 100 179744 101 212702 103 360797 106 399047 108 23822 111 143268 115 345639 116 115688 117 127476 123 11225 124 389351 126 98380 127 32931
1782 ((.(.((..)(..))))(.((..)(.(.(..)))))) 1 2048 7497348192 134217696 59 1 227573 2 91591 3 82339 8 128924 12 64368 13 303184 17 20636 18 164819 19 69227 20 322144 21 53601 26 133660 27 240060 32 128222 34 15826 41 171121 42 120934 46 313381 48 77842 49 198516 52 5840 53 181838 55 60900 57 127498 58 76545 60 128582 64 102480 67 89258 72 304026 74 187137 75 125078 77 91712 78 110329 79 62446 81 111978 82 53653 84 142018 85 111323 87 441344 89 14344 92 316289 93 15953 96 200751 97 67233 102 275355 103 173359 105 183054 108 130032 109 48575 111 203065 112 139464 114 85091 115 233549 116 69737 117 42655 121 18055 122 303226 126 146081 127 280785
1783 ((.(.((..)(..))))(.((..)((..)(..))))) 1 2048 15414267456 268435488 50 0 192725 2 239285 3 203291 4 178379 5 116854 8 112688 9 107242 10 142209 11 274280 12 119288 13 309501 16 18781 17 269668 18 149024 19 63888 20 223538 21 44775 23 21965 25 179768 26 241420 28 75265 30 268893 31 184277 32 142545 33 67839 34 155616 35 90044 36 118363 37 142341 39 397037 40 182803 41 67611 42 135195 43 62255 44 189276 46 229157 47 201372 48 191964 49 167406 50 135033 52 107794 53 124032 54 496330 55 64920 56 157564 57 442498 58 49128 59 145821 60 26124 63 361537
1784 ((.(.((..)(..))))(.((.(..))(.(..))))) 1 2048 113024 2048 128 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1 64 1 65 1 66 1 67 1 68 1 69 1 70 1 71 1 72 1 73 1 74 1 75 1 76 1 77 1 78 1 79 1 80 1 81 1 82 1 83 1 84 1 85 1 86 1 87 1 88 1 89 1 90 1 91 1 92 1 93 1 94 1 95 1 96 1 97 1 98 1 99 1 100 1 101 1 102 1 103 1 104 1 105 1 106 1 107 1 108 1 109 1 110 1 111 1 112 1 113 1 114 1 115 1 116 1 117 1 118 1 119 1 120 1 121 1 122 1 123 1 124 1 125 1 126 1 127 1
1785 ((.(.((..)(..))))((..)(.(.(.(..)))))) 1 2048 115328 2048 128 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1 64 1 65 1 66 1 67 1 68 1 69 1 70 1 71 1 72 1 73 1 74 1 75 1 76 1 77 1 78 1 79 1 80 1 81 1 82 1 83 1 84 1 85 1 86 1 87 1 88 1 89 1 90 1 91 1 92 1 93 1 94 1 95 1 96 1 97 1 98 1 99 1 100 1 101 1 102 1 103 1 104 1 105 1 106 1 107 1 108 1 109 1 110 1 111 1 112 1 113 1 114 1 115 1 116 1 117 1 118 1 119 1 120 1 121 1 122 1 123 1 124 1 125 1 126 1 127 1
1786 ((.(.((..)(..))))((..)(.((..)(..))))) 1 2048 115456 2048 64 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1
1787 ((.(.((..)(..))))((..)((..)(.(..))))) 1 2048 114688 2048 64 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1
1788 ((.(.((..)(..))))((.(..))(.(.(..))))) 1 2048 7251322496 134217728 39 11 277035 12 106408 17 52066 22 369637 26 137084 27 209644 29 310879 30 108837 31 61568 35 420207 36 409856 42 81337 45 281478 46 188438 47 31706 50 76822 51 160341 53 190732 55 179016 56 278640 58 245297 61 43298 66 540684 69 311771 70 118350 73 180333 79 278471 80 52540 87 262470 88 23761 89 512961 92 96312 102 201114 108 185550 110 161600 112 462730 118 135559 123 157503 127 486573
1789 ((.(.((..)(..))))((.(..))((..)(..)))) 1 2048 113728 2048 64 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1
1790 ((.((..)(.(..))))(.(.(.(.(.(..))))))) 1 2048 3783949008 67108856 66 7 33377 9 226952 15 84912 16 62931 19 212448 28 92373 34 135251 43 110715 45 53169 47 52226 50 74019 52 97940 59 181691 60 117713 62 126582 65 36145 72 140432 76 197300 81 119339 86 35612 89 87833 90 152687 93 28886 95 113460 96 129145 97 35376 98 294787 111 236482 117 118855 118 227918 127 19652 131 191870 142 25413 144 68087 145 97342 151 183352 154 260040 156 46864 160 233496 161 44002 167 33912 171 157841 172 348115 174 63399 181 234624 182 71326 186 65792 190 14380 196 58881 198 135997 199 162944 202 125211 205 158065 207 78253 213 228970 216 111133 222 111501 225 230008 227 8336 237 86950 241 29700 246 170401 249 253011 250 260517 254 174477 255 228189
1791 ((.((..)(.(..))))(.(.(.((..)(..)))))) 0 2048 7269828984 134217744 54 1921 71700 1923 141435 1926 84104 1928 299198 1932 94076 1938 259639 1941 290081 1942 107589 1943 19200 1946 106587 1947 112255 1948 5956 1949 27054 1952 57458 1954 119855 1955 86691 1959 133285 1961 202253 1964 189879 1967 56373 1968 81825 1971 179013 1973 201611 1976 149429 1978 186576 1981 120452 1982 198895 1983 81467 1984 188976 1986 7491 1993 227125 1995 307796 2002 106336 2004 245513 2005 143891 2009 174921 2010 6601 2011 88149 2012 44923 2014 230614 2015 249309 2017 293796 2021 271036 2022 219141 2023 176002 2030 344591 2033 133769 2034 316536 2037 39621 2038 89618 2041 254799 2043 41914 2044 328720 2047 193485
1792 ((.((..)(.(..))))(.(.((..)(.(..)))))) 1 2048 7596453888 134217744 65 1 112987 2 78194 3 45985 5 114535 11 115659 12 66762 13 38918 16 138082 17 156259 22 89086 25 51301 26 256325 28 196395 32 302064 33 12782 38 205031 39 112147 40 48876 41 244357 46 135583 47 147346 48 2071 49 40099 50 163554 51 110132 52 126514 59 106674 61 273657 62 179617 64 154549 67 137820 68 52479 71 182890 72 61321 73 184901 74 104548 76 100326 78 238115 79 96951 81 93871 82 106085 84 34531 85 155967 89 91631 90 223314 95 95782 97 11097 98 3921 100 26471 101 126132 102 159581 105 183277 107 199745 108 195968 110 121495 113 200362 114 163777 117 270964 118 175183 119 128591 120 103488 124 160705 125 45503 126 91605 127 234671
1793 ((.((..)(.(..))))(.((..)(.(.(..)))))) 1 2048 7481837408 134217776 54 0 56131 1 233828 8 371663 14 262424 16 165102 17 6310 21 54055 22 57996 23 136124 25 116685 27 229724 31 184342 34 123060 38 189504 41 325604 44 27641 45 115737 50 279267 51 109038 54 220279 56 127064 60 51205 61 177184 64 114388 65 31404 67 144855 71 187580 74 13550 77 180369 78 46223 79 98128 81 316297 83 39867 84 153829 86 204251 87 32784 90 247678 92 333092 93 134980 97 118446 99 108695 101 29554 106 212745 107 263617 108 243661 109 179136 110 72754 112 245000 114 54278 115 69840 117 417643 122 135050 123 6812 127 332138
1794 ((.((..)(.(..))))(.((..)((..)(..))))) 1 2048 116608 2048 64 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1
1795 ((.((..)(.(..))))(.((.(..))(.(..))))) 1 2048 111872 2048 128 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1 64 1 65 1 66 1 67 1 68 1 69 1 70 1 71 1 72 1 73 1 74 1 75 1 76 1 77 1 78 1 79 1 80 1 81 1 82 1 83 1 84 1 85 1 86 1 87 1 88 1 89 1 90 1 91 1 92 1 93 1 94 1 95 1 96 1 97 1 98 1 99 1 100 1 101 1 102 1 103 1 104 1 105 1 106 1 107 1 108 1 109 1 110 1 111 1 112 1 113 1 114 1 115 1 116 1 117 1 118 1 119 1 120 1 121 1 122 1 123 1 124 1 125 1 126 1 127 1
1796 ((.((..)(.(..))))((..)(.(.(.(..)))))) 1 2048 113792 2048 128 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1 64 1 65 1 66 1 67 1 68 1 69 1 70 1 71 1 72 1 73 1 74 1 75 1 76 1 77 1 78 1 79 1 80 1 81 1 82 1 83 1 84 1 85 1 86 1 87 1 88 1 89 1 90 1 91 1 92 1 93 1 94 1 95 1 96 1 97 1 98 1 99 1 100 1 101 1 102 1 103 1 104 1 105 1 106 1 107 1 108 1 109 1 110 1 111 1 112 1 113 1 114 1 115 1 116 1 117 1 118 1 119 1 120 1 121 1 122 1 123 1 124 1 125 1 126 1 127 1
1797 ((.((..)(.(..))))((..)(.((..)(..))))) 1 2048 114688 2048 64 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1
1798 ((.((..)(.(..))))((..)((..)(.(..))))) 1 2048 113536 2048 64 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1
1799 ((.((..)(.(..))))((.(..))(.(.(..))))) 1 2048 7258728608 134217728 50 0 15411 4 236897 14 171285 15 18414 17 144149 18 281069 27 147727 29 317786 30 77809 33 139028 34 285939 36 98337 37 275485 41 52829 43 292092 45 86635 49 31599 51 110007 53 109819 54 306087 56 278532 57 214466 61 239332 62 211016 63 139314 65 40745 69 199512 72 487374 75 176880 77 92491 80 77104 83 274777 84 189686 87 349516 89 79069 90 116553 92 132784 94 44689 98 296539 99 91417 101 210901 103 95288 105 33919 108 191718 111 207453 114 145368 120 135499 124 283024 125 33556 126 121682
1800 ((.((..)(.(..))))((.(..))((..)(..)))) 1 2048 112576 2048 64 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1
1801 (((..)(.(.(..))))(.(.(.(.(.(..))))))) 1 2048 115392 2048 256 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1 64 1 65 1 66 1 67 1 68 1 69 1 70 1 71 1 72 1 73 1 74 1 75 1 76 1 77 1 78 1 79 1 80 1 81 1 82 1 83 1 84 1 85 1 86 1 87 1 88 1 89 1 90 1 91 1 92 1 93 1 94 1 95 1 96 1 97 1 98 1 99 1 100 1 101 1 102 1 103 1 104 1 105 1 106 1 107 1 108 1 109 1 110 1 111 1 112 1 113 1 114 1 115 1 116 1 117 1 118 1 119 1 120 1 121 1 122 1 123 1 124 1 125 1 126 1 127 1 128 1 129 1 130 1 131 1 132 1 133 1 134 1 135 1 136 1 137 1 138 1 139 1 140 1 141 1 142 1 143 1 144 1 145 1 146 1 147 1 148 1 149 1 150 1 151 1 152 1 153 1 154 1 155 1 156 1 157 1 158 1 159 1 160 1 161 1 162 1 163 1 164 1 165 1 166 1 167 1 168 1 169 1 170 1 171 1 172 1 173 1 174 1 175 1 176 1 177 1 178 1 179 1 180 1 181 1 182 1 183 1 184 1 185 1 186 1 187 1 188 1 189 1 190 1 191 1 192 1 193 1 194 1 195 1 196 1 197 1 198 1 199 1 200 1 201 1 202 1 203 1 204 1 205 1 206 1 207 1 208 1 209 1 210 1 211 1 212 1 213 1 214 1 215 1 216 1 217 1 218 1 219 1 220 1 221 1 222 1 223 1 224 1 225 1 226 1 227 1 228 1 229 1 230 1 231 1 232 1 233 1 234 1 235 1 236 1 237 1 238 1 239 1 240 1 241 1 242 1 243 1 244 1 245 1 246 1 247 1 248 1 249 1 250 1 251 1 252 1 253 1 254 1 255 1
1802 (((..)(.(.(..))))(.(.(.((..)(..)))))) 1 2048 7578544352 134217776 63 0 87780 1 285131 10 135786 21 156063 22 206066 25 116687 26 82298 29 166025 30 246675 31 50926 34 1713 36 23483 37 214508 38 114479 39 58726 40 162151 45 56901 46 175923 48 299974 49 34398 51 301325 52 114342 55 109895 56 101871 57 101045 62 198349 64 53228 68 181241 69 118715 72 93092 75 203327 76 104463 79 9502 81 53820 82 317888 83 123741 85 124271 86 235668 87 22189 89 189957 90 52519 92 223279 93 29206 98 161668 99 90243 101 148315 102 122953 106 77138 107 254845 108 181710 109 66950 110 74294 112 92740 114 22128 115 11911 117 192294 118 162518 119 143166 120 183483 121 75660 123 180684 125 215092 127 192193
1803 (((..)(.(.(..))))(.(.((..)(.(..)))))) 1 2048 7466879968 134217664 57 2 208337 5 254777 7 42893 8 22802 9 386460 12 129126 13 34102 14 263622 16 88325 20 32952 34 250624 36 133933 41 19951 43 72670 44 175996 49 35013 50 80468 51 37581 52 272113 55 153314 57 31056 59 449744 60 27801 61 274339 62 150206 64 138042 68 64222 71 27116 73 189144 75 1334 77 39305 79 93792 82 218941 83 41328 85 35930 87 433785 88 254566 89 190591 92 170583 93 7971 94 147442 97 100000 98 43440 99 237516 101 224361 102 119114 103 181134 106 202348 107 217986 109 233039 110 343238 112 109374 114 209347 117 164311 120 181896 121 16239 127 122964
1804 (((..)(.(.(..))))(.((..)(.(.(..)))))) 1 2048 112640 2048 128 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1 64 1 65 1 66 1 67 1 68 1 69 1 70 1 71 1 72 1 73 1 74 1 75 1 76 1 77 1 78 1 79 1 80 1 81 1 82 1 83 1 84 1 85 1 86 1 87 1 88 1 89 1 90 1 91 1 92 1 93 1 94 1 95 1 96 1 97 1 98 1 99 1 100 1 101 1 102 1 103 1 104 1 105 1 106 1 107 1 108 1 109 1 110 1 111 1 112 1 113 1 114 1 115 1 116 1 117 1 118 1 119 1 120 1 121 1 122 1 123 1 124 1 125 1 126 1 127 1
1805 (((..)(.(.(..))))(.((..)((..)(..))))) 1 2048 113920 2048 64 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1
1806 (((..)(.(.(..))))(.((.(..))(.(..))))) 1 2048 111872 2048 128 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1 64 1 65 1 66 1 67 1 68 1 69 1 70 1 71 1 72 1 73 1 74 1 75 1 76 1 77 1 78 1 79 1 80 1 81 1 82 1 83 1 84 1 85 1 86 1 87 1 88 1 89 1 90 1 91 1 92 1 93 1 94 1 95 1 96 1 97 1 98 1 99 1 100 1 101 1 102 1 103 1 104 1 105 1 106 1 107 1 108 1 109 1 110 1 111 1 112 1 113 1 114 1 115 1 116 1 117 1 118 1 119 1 120 1 121 1 122 1 123 1 124 1 125 1 126 1 127 1
1807 (((..)(.(.(..))))((..)(.(.(.(..)))))) 1 2048 111104 2048 128 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1 64 1 65 1 66 1 67 1 68 1 69 1 70 1 71 1 72 1 73 1 74 1 75 1 76 1 77 1 78 1 79 1 80 1 81 1 82 1 83 1 84 1 85 1 86 1 87 1 88 1 89 1 90 1 91 1 92 1 93 1 94 1 95 1 96 1 97 1 98 1 99 1 100 1 101 1 102 1 103 1 104 1 105 1 106 1 107 1 108 1 109 1 110 1 111 1 112 1 113 1 114 1 115 1 116 1 117 1 118 1 119 1 120 1 121 1 122 1 123 1 124 1 125 1 126 1 127 1
1808 (((..)(.(.(..))))((..)(.((..)(..))))) 1 2048 111616 2048 64 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1
1809 (((..)(.(.(..))))((..)((..)(.(..))))) 1 2048 14552449536 268435488 29 0 332240 1 150078 2 441269 8 201853 11 258548 12 795219 15 678975 17 80504 19 256275 21 404401 22 262798 27 148458 29 22608 33 166875 37 181804 38 514420 41 274600 44 80646 45 348831 46 260332 47 264381 48 337036 50 95289 51 352242 52 265080 53 155818 57 441931 58 314953 62 301145
1810 (((..)(.(.(..))))((.(..))(.(.(..))))) 1 2048 7267974560 134217680 58 1 66505 2 113374 4 89265 6 12649 9 6691 10 130110 15 138119 16 217728 17 147849 18 17357 23 268229 24 121791 25 63393 26 170791 29 194894 31 50193 32 212853 33 339459 34 166815 39 199543 41 48258 42 36129 43 41193 45 163210 46 119177 53 43744 54 282052 56 9633 57 172413 58 148279 59 14775 60 229015 63 112545 64 69328 67 164745 68 336555 73 200054 74 231545 75 160980 76 341850 78 10475 81 96656 82 279176 85 239052 98 57183 101 133234 102 176410 104 108832 107 157567 111 140315 115 303728 116 105706 120 67052 121 165017 122 35921 123 223954 125 194301 126 240938
1811 (((..)(.(.(..))))((.(..))((..)(..)))) 1 2048 110848 2048 64 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1
1812 (((..)((..)(..)))(.(.(.(.(.(..))))))) 1 2048 116480 2048 128 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1 64 1 65 1 66 1 67 1 68 1 69 1 70 1 71 1 72 1 73 1 74 1 75 1 76 1 77 1 78 1 79 1 80 1 81 1 82 1 83 1 84 1 85 1 86 1 87 1 88 1 89 1 90 1 91 1 92 1 93 1 94 1 95 1 96 1 97 1 98 1 99 1 100 1 101 1 102 1 103 1 104 1 105 1 106 1 107 1 108 1 109 1 110 1 111 1 112 1 113 1 114 1 115 1 116 1 117 1 118 1 119 1 120 1 121 1 122 1 123 1 124 1 125 1 126 1 127 1
1813 (((..)((..)(..)))(.(.(.((..)(..)))))) 1 2048 15322488960 268435488 49 0 155751 1 145195 5 190116 9 162355 10 161685 11 171669 12 144606 14 86196 15 333474 17 127346 18 276584 19 197133 20 230444 21 83720 22 104110 23 328494 24 137755 25 132462 26 121768 27 47790 28 216529 30 173313 32 233155 33 134698 34 331270 35 40792 36 67696 37 56569 38 239188 39 376624 40 42184 41 48856 42 188262 43 93131 44 188444 45 174439 49 98616 50 243617 52 91813 53 248847 55 7239 56 144794 57 384411 58 158345 59 168580 60 181698 61 90720 62 105757 63 520369
1814 (((..)((..)(..)))(.(.((..)(.(..)))))) 1 2048 116608 2048 64 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1
1815 (((..)((..)(..)))(.((..)(.(.(..)))))) 1 2048 113920 2048 64 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1
1816 (((..)((..)(..)))(.((..)((..)(..))))) 1 2048 29429305216 536870976 22 17 953934 18 301853 19 31733 22 412968 23 642539 24 261848 25 97104 26 573077 27 742504 28 625923 30 529498 31 97273 32 258671 37 124182 45 470452 78 68401 131 653570 263 237109 266 158441 271 525659 516 262366 1026 359504
1817 (((..)((..)(..)))(.((.(..))(.(..))))) 1 2048 114688 2048 64 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1
1818 (((..)((..)(..)))((..)(.(.(.(..)))))) 1 2048 111616 2048 64 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1
1819 (((..)((..)(..)))((..)(.((..)(..))))) 1 2048 29018118784 536870976 18 0 716893 3 633856 4 245676 5 9013 7 174790 10 410117 11 600707 13 337544 14 829108 24 365360 25 188323 26 550713 27 553995 29 1086124 30 163968 31 103573 51 501718 1046 917131
1820 (((..)((..)(..)))((..)((..)(.(..))))) 1 2048 29095960704 536870912 21 1 969164 2 161970 4 548288 6 943439 7 468875 8 53992 9 155838 10 175430 11 375854 12 3595 13 337859 16 189638 17 249763 18 631000 21 140300 23 914868 24 534688 27 576410 28 528096 29 426250 30 3291
1821 (((..)((..)(..)))((.(..))(.(.(..))))) 1 2048 110848 2048 64 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1
1822 (((..)((..)(..)))((.(..))((..)(..)))) 1 2048 29021745280 536870848 24 5 281946 6 600052 13 421615 14 606978 15 131914 16 190074 17 294886 18 696881 19 116851 20 579369 21 318247 22 77179 23 424644 24 346962 25 364315 26 347064 27 477692 28 535685 29 214586 30 100411 31 284472 137 396031 256 385443 257 195310
1823 (((.(..))(.(..)))(.(.(.(.(.(..))))))) 1 2048 114240 2048 256 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1 64 1 65 1 66 1 67 1 68 1 69 1 70 1 71 1 72 1 73 1 74 1 75 1 76 1 77 1 78 1 79 1 80 1 81 1 82 1 83 1 84 1 85 1 86 1 87 1 88 1 89 1 90 1 91 1 92 1 93 1 94 1 95 1 96 1 97 1 98 1 99 1 100 1 101 1 102 1 103 1 104 1 105 1 106 1 107 1 108 1 109 1 110 1 111 1 112 1 113 1 114 1 115 1 116 1 117 1 118 1 119 1 120 1 121 1 122 1 123 1 124 1 125 1 126 1 127 1 128 1 129 1 130 1 131 1 132 1 133 1 134 1 135 1 136 1 137 1 138 1 139 1 140 1 141 1 142 1 143 1 144 1 145 1 146 1 147 1 148 1 149 1 150 1 151 1 152 1 153 1 154 1 155 1 156 1 157 1 158 1 159 1 160 1 161 1 162 1 163 1 164 1 165 1 166 1 167 1 168 1 169 1 170 1 171 1 172 1 173 1 174 1 175 1 176 1 177 1 178 1 179 1 180 1 181 1 182 1 183 1 184 1 185 1 186 1 187 1 188 1 189 1 190 1 191 1 192 1 193 1 194 1 195 1 196 1 197 1 198 1 199 1 200 1 201 1 202 1 203 1 204 1 205 1 206 1 207 1 208 1 209 1 210 1 211 1 212 1 213 1 214 1 215 1 216 1 217 1 218 1 219 1 220 1 221 1 222 1 223 1 224 1 225 1 226 1 227 1 228 1 229 1 230 1 231 1 232 1 233 1 234 1 235 1 236 1 237 1 238 1 239 1 240 1 241 1 242 1 243 1 244 1 245 1 246 1 247 1 248 1 249 1 250 1 251 1 252 1 253 1 254 1 255 1
1824 (((.(..))(.(..)))(.(.(.((..)(..)))))) 1 2048 113024 2048 128 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1 64 1 65 1 66 1 67 1 68 1 69 1 70 1 71 1 72 1 73 1 74 1 75 1 76 1 77 1 78 1 79 1 80 1 81 1 82 1 83 1 84 1 85 1 86 1 87 1 88 1 89 1 90 1 91 1 92 1 93 1 94 1 95 1 96 1 97 1 98 1 99 1 100 1 101 1 102 1 103 1 104 1 105 1 106 1 107 1 108 1 109 1 110 1 111 1 112 1 113 1 114 1 115 1 116 1 117 1 118 1 119 1 120 1 121 1 122 1 123 1 124 1 125 1 126 1 127 1
1825 (((.(..))(.(..)))(.(.((..)(.(..)))))) 1 2048 111872 2048 128 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1 64 1 65 1 66 1 67 1 68 1 69 1 70 1 71 1 72 1 73 1 74 1 75 1 76 1 77 1 78 1 79 1 80 1 81 1 82 1 83 1 84 1 85 1 86 1 87 1 88 1 89 1 90 1 91 1 92 1 93 1 94 1 95 1 96 1 97 1 98 1 99 1 100 1 101 1 102 1 103 1 104 1 105 1 106 1 107 1 108 1 109 1 110 1 111 1 112 1 113 1 114 1 115 1 116 1 117 1 118 1 119 1 120 1 121 1 122 1 123 1 124 1 125 1 126 1 127 1
1826 (((.(..))(.(..)))(.((..)(.(.(..)))))) 1 2048 111872 2048 128 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1 64 1 65 1 66 1 67 1 68 1 69 1 70 1 71 1 72 1 73 1 74 1 75 1 76 1 77 1 78 1 79 1 80 1 81 1 82 1 83 1 84 1 85 1 86 1 87 1 88 1 89 1 90 1 91 1 92 1 93 1 94 1 95 1 96 1 97 1 98 1 99 1 100 1 101 1 102 1 103 1 104 1 105 1 106 1 107 1 108 1 109 1 110 1 111 1 112 1 113 1 114 1 115 1 116 1 117 1 118 1 119 1 120 1 121 1 122 1 123 1 124 1 125 1 126 1 127 1
1827 (((.(..))(.(..)))(.((..)((..)(..))))) 1 2048 114688 2048 64 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1
1828 (((.(..))(.(..)))(.((.(..))(.(..))))) 1 2048 7266803616 134217744 51 1 257556 8 228893 15 126294 23 27262 25 7774 26 203060 29 38934 30 161002 31 180974 38 272695 43 148768 47 1800 48 118885 52 334168 55 66461 57 266663 65 166871 67 174225 70 187820 71 58898 72 25878 73 166399 74 67871 76 222788 79 165317 81 162577 84 267131 85 70550 86 37748 87 410407 88 233008 90 148620 91 239857 92 136742 93 60902 97 42431 98 456359 101 102936 102 66297 104 272286 108 199587 109 287882 112 112450 113 124007 114 108658 116 55180 117 87008 122 162184 123 317687 125 190766 127 358093
1829 (((.(..))(.(..)))((..)(.(.(.(..)))))) 1 2048 113408 2048 128 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1 64 1 65 1 66 1 67 1 68 1 69 1 70 1 71 1 72 1 73 1 74 1 75 1 76 1 77 1 78 1 79 1 80 1 81 1 82 1 83 1 84 1 85 1 86 1 87 1 88 1 89 1 90 1 91 1 92 1 93 1 94 1 95 1 96 1 97 1 98 1 99 1 100 1 101 1 102 1 103 1 104 1 105 1 106 1 107 1 108 1 109 1 110 1 111 1 112 1 113 1 114 1 115 1 116 1 117 1 118 1 119 1 120 1 121 1 122 1 123 1 124 1 125 1 126 1 127 1
1830 (((.(..))(.(..)))((..)(.((..)(..))))) 1 2048 113920 2048 64 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1
1831 (((.(..))(.(..)))((..)((..)(.(..))))) 1 2048 113536 2048 64 0 1 1 1 2 1 3 1 4 1 5 1 6 1 7 1 8 1 9 1 10 1 11 1 12 1 13 1 14 1 15 1 16 1 17 1 18 1 19 1 20 1 21 1 22 1 23 1 24 1 25 1 26 1 27 1 28 1 29 1 30 1 31 1 32 1 33 1 34 1 35 1 36 1 37 1 38 1 39 1 40 1 41 1 42 1 43 1 44 1 45 1 46 1 47 1 48 1 49 1 50 1 51 1 52 1 53 1 54 1 55 1 56 1 57 1 58 1 59 1 60 1 61 1 62 1 63 1
1832 (((.(..))(.(..)))((.(..))(.(.(..))))) 2 4096 3359653480320 64424511360 49 3 1675196 9 1904042 14 1594283 17 2273934 19 393549 22 1823625 28 2108395 29 109810 30 610608 33 1232998 38 1171594 39 2411286 42 2624468 44 1111547 45 1147993 48 2125424 52 770384 53 1128830 54 632120 55 158110 59 4547605 60 1209905 61 788726 65 701199 68 4546473 70 154001 72 730755 82 1207027 83 242313 85 339154 87 226610 90 362332 91 4256147 92 460441 93 1100570 96 182171 103 1949675 106 1990213 107 1833967 109 2238568 114 2793057 117 2105308 119 458648 121 687495 122 377736 124 2160379 1091 1052249 1097 360556 1102 1037390
1833 (((.(..))(.(..)))((.(..))((..)(..)))) 2 4096 848963520000 16106112000 27 1 148800 2 148800 3 104625 4 158100 7 392925 8 148800 10 497550 13 497550 17 148800 20 158100 22 148800 23 497550 25 402225 26 497550 28 148800 29 95325 33 469650 36 190650 38 469650 43 497550 44 469650 49 469650 50 162750 52 190650 54 306900 59 497550 60 469650
```

#### `gridAudit25b.cpp`

```cpp
// Smart-turtle: full labelled-subset audit of the 3 by 13 grid inequalities.
// All choices of hidden tree on 13 named leaves, no symmetry reduction in this DP.
#include <iostream>
#include <string>
#include <vector>
#include <array>
#include <algorithm>
#include <numeric>
#include <cassert>
#include <bit>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <cstdint>
#ifdef NDEBUG
#error Assertions must be on
#endif
using namespace std;
using Int = int64_t;
using Part = pair<unsigned,unsigned>;
using Vec = array<int,12>;
struct Atom { bool smooth; unsigned cherries; Vec signs; Int amount; };
struct Audit {
    int nodes=0, c=0;
    vector<Part> tops,cherries;
    unsigned parse(const string &s,size_t &i) {
        assert(i<s.size());
        if(s[i++]=='.'){assert(nodes<13);return 1u<<nodes++;}
        assert(s[i-1]=='(');
        auto a=parse(s,i), b=parse(s,i);
        assert(s.at(i++)==')');
        (popcount(a|b)==2?cherries:tops).push_back({a,b});
        return a|b;
    }
    vector<Atom> strategy;
    Int recover=0,W=0;
    unordered_map<string,Int> memo;
    Int absmean[8][7][64]{};
    void setup(string s,int mode,int width,int terms) {
        size_t i=0;
        auto full=parse(s,i);
        c=int(cherries.size());
        assert(full==8191 && nodes==13 && i==s.size() && c<=6 && int(tops.size())==12-c);
        int rate= mode==2?60:1;
        int base=1<<(11-c);
        assert(mode>=0 && mode<=2 && width==(mode==2?4096:2048));
        for(int r=0;r<=7;r++)for(int j=0;j<=c;j++)for(int x=0;x+j<64;x++){
            Int a=0;
            for(int e=0;e<(1<<j);e++){
                int t=abs(x+2*popcount(unsigned(e))-j);
                if(mode!=2||r==7)a+=rate*t;
                else {
                    // All optimizers of a*v + r*(1-v*v)/4 are on the 1/60 mesh, 0<=r<=6.
                    int m=0;
                    for(int u=0;u<=60;u++)m=max(m,240*t*u+r*(3600-u*u));
                    assert(m%240==0);
                    a+=m/240;
                }
            }
            absmean[r][j][x]=a<<(c-j);
        }
        for(int z=0;z<terms;z++){
            int id;Int w;cin>>id>>w;
            assert(cin && id>=0 && id<width && w>0 && w<=(1<<28));
            int u=id%base;
            unsigned keep=(id%2048)/base;
            // Last coordinate fixed +1. Earlier coordinates were appended by doubling.
            Vec f{};
            for(int j=0;j<int(tops.size());++j)f[j]=((u>>j)&1)?-1:1;
            strategy.push_back({id>=2048,keep,f,w});
            W+=w;
            recover+=w*(c-popcount(keep))*(1<<c)*(id<2048?rate:45);
        }
        assert(W>0 && W<=1<<28);
        W*=rate<<c;
    }
    Int cost(unsigned a,unsigned b){
        unsigned mask=0;
        for(int j=0;j<c;++j){
            auto [x,y]=cherries[j];
            if(((a&x)&&(b&y))||((a&y)&&(b&x)))mask|=1u<<j;
        }
        Vec det{};
        string key(1,char(mask));
        for(int j=0;j<int(tops.size());j++){
            auto [x,y]=tops[j];
            det[j]=popcount(a&x)*popcount(b&y)-popcount(b&x)*popcount(a&y);
            assert(abs(det[j])<=42);
            key.push_back(char(det[j]+64));
        }
        auto where=memo.find(key);
        if(where!=memo.end())return where->second;
        Int fee=0;
        for(auto &p:strategy){
            int z=inner_product(det.begin(),det.end(),p.signs.begin(),0);
            int k=popcount(p.cherries&mask);
            assert(abs(z)+k<=42);
            fee+=p.amount*absmean[p.smooth?popcount(mask&~p.cherries):7][k][abs(z)];
        }
        memo[key]=fee;
        return fee;
    }
    Int price(){
        array<Int,8192> dp{};
        for(unsigned s=1;s<8192;++s)if(popcount(s)>1){
            unsigned bit=s&(~s+1);
            Int best=Int(1)<<60;
            int found=0;
            for(unsigned a=(s^bit);a;a=(a-1)&(s^bit)){
                unsigned b=s^a;
                assert(a && b && (a&b)==0);
                ++found;
                Int v=dp[a]+dp[b];
                if(v<best)best=min(best,v+cost(a,b));
            }
            assert(found==(1<<(popcount(s)-1))-1);
            dp[s]=best;
        }
        return 3*dp.back()+recover;
    }
};
int main(int argc,char **argv){
    ios::sync_with_stdio(false);
    int id,mode,width,terms,n=0,proof=0;
    string text;
    Int claim,den;
    unordered_set<string> distinct;
    while(cin>>id){
        cin>>text>>mode>>width>>claim>>den>>terms;
        assert(cin && distinct.insert(text).second && terms>0 && terms<=width);
        Audit a;
        a.setup(text,mode,width,terms);
        Int v=a.price();
        cout<<id<<" "<<v<<" "<<a.W<<" "<<(v>54*a.W)<<endl;
        assert(v==claim && a.W==den);
        ++n;
        proof+=(v>54*a.W);
    }
    assert(cin.eof() && argc==2 && n==stoi(argv[1]));
    cout<<"verified "<<n<<" exclude "<<proof<<" remain "<<n-proof<<endl;
}
```

#### `expandGrid25.cpp`

```cpp
#ifdef NDEBUG
#error Enable assertions
#endif
#include <map>
#include <compare>
#include <bit>
#include <stdexcept>
#include <cstdlib>
#include <cstdint>
#include <set>
#include <tuple>
// Project selected cherry signs to zero, then recover their odd multiplicities. Smart-turtle.
// Cherry-averaged split DP for a fixed column tree in a three-by-thirteen grid.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iostream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#include <numeric>
using namespace std;
using I=long long;
int num(int v){return __builtin_popcount(v);}
struct Oracle {
 int n=0,c,z,full,core;
 int table[7][8][60]{};
 vector<unsigned char> mask;
 vector<pair<int,int>> ch,up;
 int read(const char *&p){
    if(*p=='.'){assert(n<13);++p;return 1<<n++;}
    assert(*p=='(');++p;
    int l=read(p),r=read(p);
    assert(*p==')');++p;
    (num(l|r)==2?ch:up).emplace_back(l,r);
    return l|r;
 }
 int canon(int v){
   for(auto [l,r]:ch)if((v&r)&&!(v&l))v^=(l|r);
   return v;
 }
 struct Edge{int a,b,h;};
 vector<vector<Edge>> V;
 vector<unsigned short> rows;
 unordered_map<string,int> memo;
 int advance(int a,int b){
    int q=0;
    for(int j=0;j<c;++j){
       auto [l,r]=ch[j];
       if (((l|r)&a) && ((l|r)&b)) q|=1<<j;
    }
    string key(1,char(q));
    int sign=0;
    for(auto [l,r]:up){
        int det=num(l&a)*num(r&b)-num(l&b)*num(r&a);
        if(det && !sign)sign=det>0?1:-1;
        key+=char(64+det*sign);
    }
    auto [it,fresh]=memo.emplace(key,int(memo.size()));
    int h=it->second;
    if(fresh){
        assert(rows.size()==size_t(h*core)); mask.push_back(q);
        vector<int> s(core); s[0]=int(key.back())-64;
        int len=1;
        for(int k=1;k<int(up.size());++k){
            int y=int(key[k])-64;
            for(int j=0;j<len;++j){
                s[len+j]=s[j]-y;
                s[j]+=y;
            }
            len*=2;
        }
        assert(len==core);
        for(int j:s){assert(abs(j)+num(q)<=42); rows.push_back(abs(j));}
    }
    return h;
 }
 Oracle(string tree){
   const char *p=tree.c_str();full=read(p);
   assert(!*p && n==13 && full==8191 && up.size()+ch.size()==12);
   c=int(ch.size()); core=1<<(11-c); z=1<<12;
    // Conditional means in [-1,1]. Mode 7 uses the odd-integer bound alone.
    for(int r=0;r<=7;++r){
        for(int t=0;t<60;++t){
            int fee=(r==7||2*t>=r)?60*t:15*r+(60/r)*t*t;
            table[0][r][t]=fee<<c;
        }
        for(int e=1;e<=c;++e)for(int t=0;t<60-e;++t){
            int v=table[e-1][r][abs(t-1)]+table[e-1][r][t+1];assert(v%2==0);
            table[e][r][t]=v/2;
        }
    }
V.resize(full+1);
   vector<int> can(full+1);
   for(int s=1;s<=full;s++)can[s]=canon(s);
   for(int s=1;s<=full;++s){
     if(can[s]!=s || num(s)==1)continue;
     for(int a=(s-1)&s; 2*a>s; a=(a-1)&s){
        int b=s-a;
        V[s].push_back({can[a],can[b],advance(a,b)});
     }
     auto &v=V[s];
     assert(int(v.size())==(1<<(num(s)-1))-1);
     for(auto &e:v)if(e.a<e.b)swap(e.a,e.b);
     for(auto e:v)assert(0<e.b && e.b<=e.a && e.a<s && num(e.a)+num(e.b)==num(s));
     auto key=[](Edge e){return array<int,3>{e.a,e.b,e.h};};
     sort(v.begin(),v.end(),[&](Edge a,Edge b){return key(a)<key(b);});
     v.erase(unique(v.begin(),v.end(),[&](Edge a,Edge b){return key(a)==key(b);}),v.end());
   }
 }
 vector<Edge> pick;
 void collect(int s,vector<int>&out){
    if(num(s)==1)return;
    auto [a,b,h]=pick[s];
    for(int k=0;k<(2<<c);k++){
       auto g=table[num(k&mask[h])][k>>c?num(~k&mask[h]):7];
       for(int j=0;j<core;++j)out[core*k+j]+=3*g[rows[h*core+j]];
    }
    collect(a,out);collect(b,out);
 }
 void solve(const vector<int>&w,I claim,I den){
    assert(*min_element(w.begin(),w.end())>=0 && accumulate(w.begin(),w.end(),0LL)<=1LL<<28);
    vector<I> cost(memo.size());
    vector<int> support;
    for(int j=0;j<z;++j)if(w[j])support.push_back(j);
    for(int h=0;h<int(cost.size());h++){
        I v=0;
        for(int j:support){
            int k=j/core;
            v+=I(w[j])*table[num(k&mask[h])][k>>c?num(~k&mask[h]):7][rows[h*core+(j&(core-1))]];
        }
        cost[h]=3*v;
    }
    pick.resize(full+1);
    vector<I> dp(full+1);
    vector<int> out(z);
    for(int s=1;s<=full;s++){
        if(V[s].empty())continue;
        I m=1LL<<60;
        for(auto e:V[s]){
            I val=dp[e.a]+dp[e.b]+cost[e.h];
            if(val<m){m=val;pick[s]=e;}
        }
        dp[s]=m;
    }

    I extra=0,weight=(60LL<<c)*accumulate(w.begin(),w.end(),0LL);
    for(int j:support)extra+=I(w[j])*((c-num((j%2048)/core))*(j<2048?60:45)<<c);
    I allowance=54*weight-extra-dp[full];
    cout<<dp[full]+extra<<" "<<weight<<" "<<double(allowance)/weight;

    assert(weight>0 && weight==den && dp[full]+extra==claim && allowance>=0);
    // edge excesses are three times one-tree costs.
    I budget=allowance*3;
    vector<I> spare(full+1,-1);
    spare[full]=budget;
    for(int s=full;s>0;s--)if(spare[s]>=0){
       for(auto [a,b,h]:V[s]){
           I v=spare[s]+dp[s]-dp[a]-dp[b]-cost[h];
           spare[a]=max(spare[a],v);spare[b]=max(spare[b],v);
       }
    }
    struct Item {
        I e=0;
        array<int,12> ids{};
        auto operator<=>(const Item &)const=default;
    };
    vector<vector<Item>> best(full+1);
    size_t total=0;
    for(int s=1;s<=full;s++)if(spare[s]>=0){
        auto &v=best[s];
        if(num(s)==1)v.emplace_back();
        for(auto [a,b,h]:V[s]){
           I e=cost[h]+dp[a]+dp[b]-dp[s];assert(e>=0);
           if(e>spare[s])continue;
           for(auto &x:best[a]){
              if(e+x.e>spare[s])break;
              for(auto &y:best[b]){
                 if(e+x.e+y.e>spare[s])break;
                 Item k;
                 k.e=e+x.e+y.e;
                 int na=num(a)-1,nb=num(b)-1;
                 merge(x.ids.begin(),x.ids.begin()+na,y.ids.begin(),y.ids.begin()+nb,k.ids.begin());
                 k.ids[na+nb]=h;
                 for(int r=na+nb;r>0 && k.ids[r]<k.ids[r-1];--r)swap(k.ids[r],k.ids[r-1]);
                 v.push_back(k);
                 if(v.size()>=2500000){throw runtime_error("heavy");}
              }
           }
        }
        sort(v.begin(),v.end());
        v.erase(unique(v.begin(),v.end()),v.end());
        total+=v.size();
        if(total>4000000){throw runtime_error("huge");}
    }
    cout<<" counts "<<best.back().size()<<" total "<<total<<" support "<<support.size()<<flush;
    vector<int> basis=support;
    for(int j=0;j<core;++j){
        basis.push_back(j);
        basis.push_back(j+2048);
        basis.push_back(j+2048-core);
    }
    // Any projection containing the weight support yields a necessary test.
    if (basis.size()>475){
        basis=support;
        for(int j=0;j<core;j++) {
            basis.push_back(j);
            if((j&3)==0)basis.push_back(j+2048-core);
        }
    }
    sort(basis.begin(),basis.end());
    basis.erase(unique(basis.begin(),basis.end()),basis.end());
    vector<int> limit;
    for(int j:basis)limit.push_back((54*60-(c-num((j%2048)/core))*(j<2048?60:45))<<c);
    int D=int(basis.size());
    cout<<" dim "<<D<<flush;
    if(I(D)*best.back().size()>105000000){throw runtime_error("many");}
    vector<int> ids(memo.size(),-1);
    vector<vector<int>> vals;
    auto add=[&](int h){
       if(ids[h]>=0)return;
       ids[h]=int(vals.size());
       vals.emplace_back();
       auto &v=vals.back();
       v.reserve(D);
       for(int j:basis){
           int k=j/core;
           v.push_back(table[num(k&mask[h])][k>>c?num(~k&mask[h]):7][rows[h*core+(j&(core-1))]]);
       }
    };
    vector<int> vec(D);
    map<vector<int>,I> seen;
    for(auto &x:best.back()){
        fill(vec.begin(),vec.end(),0);
        for(int h:x.ids){
            add(h);
            auto &q=vals[ids[h]];
            for(int r=0;r<D;++r)vec[r]+=q[r];
        }
        I charge=0;
        for(int r=0;r<D;r++)charge+=3LL*vec[r]*w[basis[r]];
        assert(charge==x.e+dp[full] && 0<=x.e && x.e<=budget);
        auto [it,fresh]=seen.try_emplace(vec,x.e);
        assert(fresh||it->second==x.e);
    }

    vector<pair<I,vector<int>>> P;
    while(!seen.empty()){
        auto v=seen.extract(seen.begin());
        P.emplace_back(v.mapped(),std::move(v.key()));
    }
    sort(P.begin(),P.end());
    size_t raw=P.size();
    for(;;){
        vector<int> lower(D,1<<28);
        for(auto &[q,v]:P)
            for(int j=0;j<D;++j)lower[j]=min(lower[j],v[j]);
        auto dropped=erase_if(P,[&](auto &kv){
            for(int j=0;j<D;++j)if(kv.second[j]+2*lower[j]>limit[j])return true;
            return false;
        });
        if(!dropped)break;
    }
    using Family=array<int,12>;

    // Recover all multisets behind a projected vector after profile filtering.
    map<vector<int>,int> index;
    int counter=0;
    for (auto &[q,v]:P) index[v]=counter++;
    vector<vector<Family>> source(P.size());
    for(auto &x:best.back()){
        fill(vec.begin(),vec.end(),0);
        for(int h:x.ids){
            auto &q=vals[ids[h]];
            for(int r=0;r<D;++r)vec[r]+=q[r];
        }
        auto it=index.find(vec);
        if(it!=index.end())source[it->second].push_back(x.ids);
    }
    for(auto &v:source)assert(!v.empty());
    index.clear();
    best.clear();
    // All 2^c cherry orientations for every word on the non-cherries.
    using Page=array<unsigned char,2048>;

    vector<vector<int>> signs(memo.size());
    for(auto &[key,index]:memo) {
        int h=index;
        auto &v=signs[h];
        v.resize(core);
        assert(int(key[0])==mask[h] && int(key.size())==int(up.size())+1);
        for(int j=0;j<core;j++){
            int r=0;
            for(int a=0;a<int(up.size());a++)r+=((j>>a)&1?-1:1)*(int(key[a+1])-64);
            assert(abs(r)==rows[h*core+j]);
            v[j]=r;
        }
    }
    long long joined=0,full=0,orients=0,excluded=0,tripleCalls=0;
    auto page=[&](const Family&t){
        Page page{};
        for(int j=0;j<core;j++)for(int a=0;a<(1<<c);a++){
            int cost=0;
            for(int h:t)cost+=abs(signs[h][j]+num(mask[h])-2*num(mask[h]&a));
            assert(cost<=78 && cost%2==0);
            page[(j<<c)+a]=(unsigned char)cost;
        }
        return page;
    };
    auto viable=[&](const Family&l,const Family&r,const Family&m) {
        ++joined;
        // Each omitted cherry contributes at least one, from an odd column.
        // All 4096 necessary mean inequalities, including those not in the projection.
        for(int k=0;k<(2<<c);k++){
            int lim=(54*60-(c-num(k% (1<<c)))*(k<(1<<c)?60:45))<<c;
            int f[1024]={};
            for(auto tr:{&l,&r,&m})for(int h:*tr){
                auto g=table[num(k&mask[h])][k>>c?num(~k&mask[h]):7];
                for(int j=0;j<core;j++)f[j]+=g[rows[h*core+j]];
            }
            for(int j=0;j<core;j++)if(f[j]>lim)return false;
        }
        ++full;
        auto A=page(l),B=page(r),C=page(m);
        int K=1<<c;
        for(int s=0;s<K;s++)for(int t=0;t<K;t++){
            ++orients;
            bool ok=true;
            for(int i=0;i<2048;i++)if(A[i]+B[i^s]+C[i^t]>54){
                ok=false;break;
            }
            if(ok){
                cout<<" MATCH "<<s<<" "<<t<<endl;
                for(auto tr:{&l,&r,&m}) {
                    cout<<"TREE ";
                    for(int h:*tr){
                       cout<<" ("<<int(mask[h]);
                       for(int j=0;j<int(up.size());j++){
                           int a=j+1==int(up.size())?0:1<<j;
                           int x=a==0?0:(signs[h][0]-signs[h][a])/2;
                           if(a==0){
                               x=signs[h][0];
                               for(int k=0;k<j;k++)x-=(signs[h][0]-signs[h][1<<k])/2;
                           }
                           cout<<","<<x;
                       }
                       cout<<")";
                    }
                    cout<<endl;
                }
                return true;
            }
        }
        return false;
    };
    auto examine=[&](int x,int y,int z){
        ++tripleCalls;
        for(auto &l:source[x])for(auto &r:source[y])for(auto &m:source[z])
            if(viable(l,r,m))return true;
        ++excluded;
        return false;
    };


    int first=0,second=0;
    for(auto &[q,v]:P){
        first+=3*q<=budget;
        second+=2*q<=budget;
    }
    cout<<" reduced "<<raw<<" retained "<<P.size()<<" first "<<first<<" second "<<second<<flush;
    using U=unsigned long long;
    long long pairs=0,passed=0,trip=0;
    int N=int(P.size());
    assert(first>0);
    const int step=(60<<c)/2;
    int words=(N+63)/64;
    vector<int> minimum(D,1<<28),maximum(D),s(D);
    for(auto &[e,v]:P)for(int j=0;j<D;++j){
         minimum[j]=min(minimum[j],v[j]);
         maximum[j]=max(maximum[j],v[j]);
    }
    vector<vector<U>> bits;
    vector<int> counts;
    vector<int> offsets(D);
    for(int j=0;j<D;++j){
        offsets[j]=int(bits.size());
        int w=(maximum[j]-minimum[j])/step;
        for(int k=0;k<w;k++){
            if(I(bits.size()+1)*words>45000000){throw runtime_error("memory");}
            bits.emplace_back(words);counts.push_back(0);
        }
        for(int i=0;i<N;++i){
            int k=(P[i].second[j]-minimum[j])/step;
            if(k<w)bits[offsets[j]+k][i/64]|=U(1)<<(i%64);
        }
        for(int k=0;k<w;++k){
            int t=offsets[j]+k;
            for(int i=0;i<words;++i){
                if(k>0)bits[t][i]|=bits[t-1][i];
                counts[t]+=__builtin_popcountll(bits[t][i]);
            }
        }
    }
    vector<int> order(D),take(D),cap(D);
    vector<int> seg(D);
    for(int j=0;j<D;j++)seg[j]=(maximum[j]-minimum[j])/step;
    vector<U> active(words);
    iota(order.begin(),order.end(),0);
    for(int x=0;x<first;++x){
        if(x && (x%1024)==0)cout<<" @x"<<x<<":"<<pairs<<":"<<trip<<flush;
        assert(x<second && second<=N);
        for(int j=0;j<D;++j)cap[j]=limit[j]-P[x].second[j]-minimum[j];
        sort(order.begin(),order.end(),[&](int i,int j){return cap[i]-maximum[i]<cap[j]-maximum[j];});
        fill(active.begin(),active.end(),~U(0));
        for(int j:order){
            int t=cap[j]-minimum[j];
            if(t<0){fill(active.begin(),active.end(),0);break;}
            int bucket=t/step;
            if(bucket>=seg[j])continue;
            const auto &v=bits[offsets[j]+bucket];
            for(int k=x/64;k<(second+63)/64;k++)active[k]&=v[k];
        }
        int hi=N;
        for(int y=x;y<second && P[x].first+2*P[y].first<=budget;++y){
            if(!(active[y/64]&(U(1)<<(y%64))))continue;
            ++pairs;
            if(pairs>=450000000LL){throw runtime_error("budget");}
            while(hi>y && P[hi-1].first+P[x].first+P[y].first>budget)--hi;
            if(hi<=y)break;
            auto &v=P[y].second;
            int h=0;
            for(int j:order){
                int a=cap[j]-v[j];
                if(a<0){h=-1;break;}
                int k=a/step;
                if(k>=seg[j])continue;
                int idx=offsets[j]+k;
                take[h]=idx;
                if(counts[idx]<counts[take[0]])swap(take[h],take[0]);
                else if(h>0 && counts[idx]<counts[take[1]])swap(take[h],take[1]);
                ++h;
            }
            if(h<0)continue;
            ++passed;
            for(int word=y/64;word*64<hi;++word){
                U mask=~U(0);
                if(word==y/64)mask<<=y%64;
                for(int i=0;i<h && mask;++i)mask&=bits[take[i]][word];
                for(;mask;mask&=mask-1){
                    int k=word*64+__builtin_ctzll(mask);
                    if(k>=hi)break;
                    auto &r=P[k].second;
                    bool ok=true;
                    for(int j:order)if(v[j]+r[j]>cap[j]+minimum[j]){ok=false;break;}
                    if(ok){
                        if(++trip==1)cout<<" candidate "<<x<<" "<<y<<" "<<k<<flush;
                        if(examine(x,y,k)){
                            cout<<" full admissible "<<x<<" "<<y<<" "<<k<<endl;
                            throw runtime_error("unresolved");
                        }
                        if(trip==1 || trip%1000==0)cout<<" @F"<<trip<<":"<<joined<<":"<<full<<flush;
                    }
                }
            }
        }
    }
    cout<<" pairs "<<pairs<<" passed "<<passed<<" triples "<<trip;
    cout<<" expanded "<<joined<<" passed4096 "<<full<<" orientations "<<orients<<" excluded "<<excluded;
    assert(excluded==trip && tripleCalls==trip);


    cout<<endl;
 }
};
int main(int argc, char**argv){
 ios::sync_with_stdio(false);
 string tree;
 int id,mode,width,count;
 I v,d;
 assert(argc==2);
 set<int> ids;
 while(cin>>id){
    cin>>tree>>mode>>width>>v>>d>>count;
    assert(cin && ids.insert(id).second && mode==2 && width==4096 && count>0 && count<=width);
    Oracle o(tree);vector<int>w(4096);
    int t,b;
    while(count--){cin>>t>>b;assert(cin && 0<=t && t<width && !w[t] && b>0 && b<=(1<<28));w[t]=b;}
    cout<<id<<" ";
    o.solve(w,v,d);
 }
 assert(cin.eof() && int(ids.size())==stoi(argv[1]));
 cout<<"all "<<ids.size()<<" excluded"<<endl;
}
```

#### `verifyGrid25.py`

```python
"""Recompute the finite upper bound for complete 3 by 13 grids.
Usage: python verifyGrid25.py ./gridAudit25b ./expandGrid25
"""
from pathlib import Path
import sys, subprocess, os, hashlib, json
import grid25
if not __debug__: raise RuntimeError('Assertions must be enabled')
def calc(file,rows):
    exe=Path(file).resolve()
    proc=subprocess.Popen([str(exe),str(len(rows))],stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    A,B=proc.communicate(''.join(s+'\n' for s in rows))
    assert proc.returncode==0 and not B,(proc.returncode,B[-200:])
    L=A.splitlines()
    assert len(L)==len(rows)+1 and all(t.split()[0]==w.split()[0]for t,w in zip(L,rows))
    return L
def verify_price(w,p):
    assert p[-1]=='verified 148 exclude 129 remain 19'
    R=[]
    for row,line in zip(w,p):
        a,b=row.split(),line.split()
        assert len(b)==4 and b[1:3]==a[4:6]
        assert 0<int(a[5]) and int(b[3])==(int(a[4])>54*int(a[5]))
        if b[3]=='0':R.append(row)
    assert len(R)==19
    return R
def verify_extra(w,p):
    assert len(w)==19 and p[-1]=='all 19 excluded'
    r=[0]*5
    for row,line in zip(w,p):
        a,b=row.split(),line.split()
        assert b[0]==a[0] and b[1:3]==a[4:6]
        v=[int(b[b.index(t)+1])for t in ('triples','expanded','passed4096','orientations','excluded')]
        assert v[0]==v[4] and v[1]>=v[0] and v[1]>=v[2]
        assert v[3]==(v[2]<<(2*a[1].count('(..)')))
        assert bool(v[0])==(a[0]=='1764')
        r=[j+k for j,k in zip(r,v)]
    assert r==[1320,1320,1320,1351680,1320]
    print('expansion',r,flush=True)
def inputs():
    a=grid25.minimum(13)
    assert len(grid25.SH[13])==983
    subset={t:grid25.string(t) for t in grid25.SH[13] if a[t]<=18*grid25.S}
    rows=Path('finalGridWeights25.txt').read_text(encoding='ascii').splitlines()
    assert len(subset)==len(rows)==148
    assert {int(s.split()[0]):s.split()[1] for s in rows}==subset
    for row in rows:
        i,tree,m,width,v,den,k,*data=row.split()
        assert len(data)==2*int(k) and 0<int(k)<=int(width)
        support=list(map(int,data[::2]));weights=list(map(int,data[1::2]))
        assert support==sorted(set(support)) and 0<=support[0]<=support[-1]<int(width)
        assert min(weights)>0 and sum(weights)<=2**28
    return rows
def main():
    rows=inputs()
    p=calc(sys.argv[1],rows)
    subset=verify_price(rows,p)
    print('uniform 835, weighted 129, checking 19 shapes',flush=True)
    verify_extra(subset,calc(sys.argv[2],subset))
    print('Every complete 3 by 13 grid has G >= 83, hence crt <= 329.')
if __name__=='__main__':main()
```

#### `countGrid25.py`

```python
"""Verify an explicit family of 39-leaf tanglegrams by direct leaf comparisons."""
from itertools import product
from math import comb
from pathlib import Path
from functools import lru_cache
from collections import Counter
from struct import pack
if not __debug__:raise RuntimeError("Enable assertions")

def tree(s):
    def parse():
        z=next(stream)
        if 'a'<=z<='m':return z
        assert z=='('
        a,b=parse(),parse()
        assert next(stream)==')'
        return (a,b)
    stream=iter(s)
    t=parse()
    assert next(stream,None)==None
    assert sorted(ch for ch in s if ch.isalpha())==list('abcdefghijklm')
    return t

def string(t,flip):
    if isinstance(t,str):return flip.get(t,t)
    return '('+''.join(sorted(string(z,flip)for z in t))+')'

def size(t):
    return 1 if isinstance(t,str) else size(t[0])+size(t[1])

U=tree('(((ab)(c(de)))((f(gh))((ij)(k(lm)))))')
ch=[]
def check(U):
    if isinstance(U,str):return
    a,b=U
    if size(a)==size(b):
        assert size(a)==1
        ch.append((a,b))
    else:
        check(a)
        check(b)
check(U)
assert len(ch)==5 and size(U[0])==5 and size(U[1])==8
def perm(j):
    d={}
    for k,(a,b)in enumerate(ch):
        if j>>k&1:d[a]=b;d[b]=a
    return d

# The last non-cherry sign, at the root, stays positive.
def orders(t):
    if isinstance(t,str):return [t]
    if size(t)==2:return [''.join(t)]
    a,b=t
    out=[]
    for i,j in product(orders(a),orders(b)):
        out.append(i+j)
        if t!=U:out.append(j+i)
    return out
ranks=[]
for s in orders(U):
    for j in range(32):
        d=perm(j)
        ranks.append({d.get(x,x):k for k,x in enumerate(s)})
assert len(ranks)==len({tuple(sorted(p.items()))for p in ranks})==2048

# Store 2048 nonnegative integers as digits in base 65536.
unit=sum(1<<(16*i)for i in range(2048))
flag=32768*unit
def at_most(x,k):
    return ((x+(32767-k)*unit)&flag)==0

@lru_cache(None)
def charge(a,b):
    pairs=list(product(a,b))
    return [abs(2*sum(p[x]<p[y] for x,y in pairs)-len(pairs))for p in ranks]
def contribution(t):
    totals=[0]*2048
    def visit(t):
        if isinstance(t,str):return t
        a,b=map(visit,t)
        values=charge(a,b)
        for i,v in enumerate(values):totals[i]+=v
        return ''.join(sorted(a+b))
    assert visit(t)=='abcdefghijklm'
    assert all(0<=v<=78 and v%2==0 for v in totals)
    return [int.from_bytes(pack('<2048H',*(totals[k^j]for k in range(2048))),'little') for j in range(32)]

def main():
    src=Path(__file__).resolve().parent
    rows=[v.split()for v in (src/'gridFamilies25.txt').read_text(encoding='ascii').splitlines()]
    groups=[tuple(map(int,line.split()))for line in (src/'gridTriplesWide25.txt').read_text(encoding='ascii').splitlines()]
    assert len(rows)==198 and len(groups)==828 and groups==sorted(set(groups))
    seen=set()
    words=[]
    for family in rows:
        assert family
        for r,row in enumerate(family):
            t=tree(row)
            orbit={string(t,perm(j))for j in range(32)}
            assert len(orbit)==32 and seen.isdisjoint(orbit)
            seen.update(orbit)
            pages=contribution(t)
            if r==0:words.append(pages)
            else:assert pages[0] in words[-1]
    assert len(seen)==630*32
    assert len(set(map(min,words)))==198
    print('distinct rows',len(seen)//32,'score orbits',len(set(map(min,words))),flush=True)
    hist=Counter()
    multiplicity=Counter()
    for a,b,c in groups:
        assert 0<=a<b<c<len(words)
        count=0
        for p in words[b]:
            v=words[a][0]+p
            for q in words[c]:
                if at_most(v+q,56):
                    assert not at_most(v+q,54)
                    count+=1
        hist[count]+=1
        multiplicity[count]+=len(rows[a])*len(rows[b])*len(rows[c])
    r=sum(k*v for k,v in hist.items())
    assert hist=={6:564,60:264} and r==19224
    k=sum(u*v for u,v in multiplicity.items())
    print("after substitution",sorted(multiplicity.items()),k)
    assert multiplicity=={6:9936,60:4320} and k==318816
    columns=2*comb(13,6)+13*comb(12,6)
    assert columns==15444
    N=3*columns*k
    print('families',len(rows),'triples',len(groups),'histogram',sorted(hist.items()))
    print('relative orientations',k,'nonisomorphic examples',N,'score',56+27,'crossings',(741-56-27)//2)
    assert N==14771382912
if __name__=='__main__':main()
```

#### `gridFamilies25.txt`

```text
(((((af)i)(ck))((dg)l))(((bh)j)(em)))
(((((af)i)(ck))((dg)l))(((eh)j)(bm))) (((((cf)i)(ak))((dg)l))(((bh)j)(em)))
(((((af)i)(cl))((dg)k))(((bh)j)(em)))
(((((af)i)(cl))((dg)k))(((eh)j)(bm))) (((((cf)i)(al))((dg)k))(((bh)j)(em)))
(((((af)i)(cl))((dg)m))(((bh)j)(ek)))
(((((af)i)(cl))((dg)m))(((bh)k)(ej))) (((((af)l)(ci))((dg)m))(((bh)j)(ek)))
(((((af)i)(cl))((dg)m))(((bj)h)(ek))) (((((af)i)(cl))((dm)g))(((bh)j)(ek))) (((((ai)f)(cl))((dg)m))(((bh)j)(ek)))
(((((af)i)(cl))((dg)m))(((bk)h)(ej))) (((((af)i)(cl))((dm)g))(((bh)k)(ej))) (((((af)l)(ci))((dg)m))(((bj)h)(ek))) (((((af)l)(ci))((dm)g))(((bh)j)(ek))) (((((ai)f)(cl))((dg)m))(((bh)k)(ej))) (((((al)f)(ci))((dg)m))(((bh)j)(ek)))
(((((af)i)(cl))((dg)k))(((bj)h)(em))) (((((af)i)(cl))((dk)g))(((bh)j)(em))) (((((ai)f)(cl))((dg)k))(((bh)j)(em)))
(((((af)i)(cl))((dg)k))(((ej)h)(bm))) (((((af)i)(cl))((dk)g))(((eh)j)(bm))) (((((ai)f)(cl))((dg)k))(((eh)j)(bm))) (((((cf)i)(al))((dg)k))(((bj)h)(em))) (((((cf)i)(al))((dk)g))(((bh)j)(em))) (((((ci)f)(al))((dg)k))(((bh)j)(em)))
(((((af)i)(dk))((cg)l))(((bh)j)(em)))
(((((af)i)(dk))((cg)l))(((eh)j)(bm))) (((((df)i)(ak))((cg)l))(((bh)j)(em)))
(((((af)i)(dk))((eg)l))(((bh)j)(cm)))
(((((af)i)(dk))((eg)l))(((ch)j)(bm))) (((((df)i)(ak))((eg)l))(((bh)j)(cm)))
(((((af)i)(dl))((cg)k))(((bh)j)(em)))
(((((af)i)(dl))((cg)k))(((eh)j)(bm))) (((((df)i)(al))((cg)k))(((bh)j)(em)))
(((((af)i)(dl))((cg)k))(((bj)h)(em))) (((((af)i)(dl))((ck)g))(((bh)j)(em))) (((((ai)f)(dl))((cg)k))(((bh)j)(em)))
(((((af)i)(dl))((cg)k))(((ej)h)(bm))) (((((af)i)(dl))((ck)g))(((eh)j)(bm))) (((((ai)f)(dl))((cg)k))(((eh)j)(bm))) (((((df)i)(al))((cg)k))(((bj)h)(em))) (((((df)i)(al))((ck)g))(((bh)j)(em))) (((((di)f)(al))((cg)k))(((bh)j)(em)))
(((((af)i)(ck))((dg)l))(((bh)m)(ej))) (((((af)k)(ci))((dg)l))(((bh)j)(em)))
(((((af)k)(ci))((dg)l))(((bh)m)(ej)))
(((((af)k)(ci))((dg)l))(((eh)j)(bm))) (((((cf)i)(ak))((dg)l))(((bh)m)(ej)))
(((((af)i)(dk))((cg)l))(((bh)m)(ej))) (((((af)k)(di))((cg)l))(((bh)j)(em)))
(((((af)k)(di))((cg)l))(((eh)j)(bm))) (((((df)i)(ak))((cg)l))(((bh)m)(ej)))
(((((af)i)(dk))((eg)l))(((bh)m)(cj))) (((((af)k)(di))((eg)l))(((bh)j)(cm)))
(((((af)k)(di))((eg)l))(((ch)j)(bm))) (((((df)i)(ak))((eg)l))(((bh)m)(cj)))
(((((af)i)(cl))((dg)k))(((bh)m)(ej))) (((((af)l)(ci))((dg)k))(((bh)j)(em)))
(((((af)l)(ci))((dg)k))(((bh)m)(ej)))
(((((af)l)(ci))((dg)k))(((eh)j)(bm))) (((((cf)i)(al))((dg)k))(((bh)m)(ej)))
(((((af)l)(ci))((dg)m))(((bh)k)(ej)))
(((((af)l)(ci))((dg)m))(((bk)h)(ej))) (((((af)l)(ci))((dm)g))(((bh)k)(ej))) (((((al)f)(ci))((dg)m))(((bh)k)(ej)))
(((((af)i)(cl))((dg)k))(((bm)h)(ej))) (((((af)i)(cl))((dk)g))(((bh)m)(ej))) (((((af)l)(ci))((dg)k))(((bj)h)(em))) (((((af)l)(ci))((dk)g))(((bh)j)(em))) (((((ai)f)(cl))((dg)k))(((bh)m)(ej))) (((((al)f)(ci))((dg)k))(((bh)j)(em)))
(((((af)l)(ci))((dg)k))(((bm)h)(ej))) (((((af)l)(ci))((dk)g))(((bh)m)(ej))) (((((al)f)(ci))((dg)k))(((bh)m)(ej)))
(((((af)l)(ci))((dg)k))(((ej)h)(bm))) (((((af)l)(ci))((dk)g))(((eh)j)(bm))) (((((al)f)(ci))((dg)k))(((eh)j)(bm))) (((((cf)i)(al))((dg)k))(((bm)h)(ej))) (((((cf)i)(al))((dk)g))(((bh)m)(ej))) (((((ci)f)(al))((dg)k))(((bh)m)(ej)))
(((((af)i)(dl))((cg)k))(((bh)m)(ej))) (((((af)l)(di))((cg)k))(((bh)j)(em)))
(((((af)l)(di))((cg)k))(((bh)m)(ej)))
(((((af)l)(di))((cg)k))(((eh)j)(bm))) (((((df)i)(al))((cg)k))(((bh)m)(ej)))
(((((af)i)(dl))((cg)k))(((bm)h)(ej))) (((((af)i)(dl))((ck)g))(((bh)m)(ej))) (((((af)l)(di))((cg)k))(((bj)h)(em))) (((((af)l)(di))((ck)g))(((bh)j)(em))) (((((ai)f)(dl))((cg)k))(((bh)m)(ej))) (((((al)f)(di))((cg)k))(((bh)j)(em)))
(((((af)l)(di))((cg)k))(((bm)h)(ej))) (((((af)l)(di))((ck)g))(((bh)m)(ej))) (((((al)f)(di))((cg)k))(((bh)m)(ej)))
(((((af)l)(di))((cg)k))(((ej)h)(bm))) (((((af)l)(di))((ck)g))(((eh)j)(bm))) (((((al)f)(di))((cg)k))(((eh)j)(bm))) (((((df)i)(al))((cg)k))(((bm)h)(ej))) (((((df)i)(al))((ck)g))(((bh)m)(ej))) (((((di)f)(al))((cg)k))(((bh)m)(ej)))
(((((af)l)(dm))((cg)i))(((bh)j)(ek)))
(((((af)l)(dm))((cg)i))(((bh)k)(ej)))
(((((af)l)(dm))((cg)i))(((bj)h)(ek))) (((((af)l)(dm))((ci)g))(((bh)j)(ek))) (((((al)f)(dm))((cg)i))(((bh)j)(ek)))
(((((af)l)(dm))((cg)i))(((bk)h)(ej))) (((((af)l)(dm))((ci)g))(((bh)k)(ej))) (((((al)f)(dm))((cg)i))(((bh)k)(ej)))
(((((af)l)(dm))((cg)i))(((eh)j)(bk)))
(((((af)l)(dm))((cg)i))(((ej)h)(bk))) (((((af)l)(dm))((ci)g))(((eh)j)(bk))) (((((al)f)(dm))((cg)i))(((eh)j)(bk)))
(((((af)l)(dm))((ci)g))(((bj)h)(ek))) (((((al)f)(dm))((cg)i))(((bj)h)(ek))) (((((al)f)(dm))((ci)g))(((bh)j)(ek)))
(((((af)l)(dm))((ci)g))(((bk)h)(ej))) (((((al)f)(dm))((cg)i))(((bk)h)(ej))) (((((al)f)(dm))((ci)g))(((bh)k)(ej)))
(((((af)l)(dm))((ci)g))(((ej)h)(bk))) (((((al)f)(dm))((cg)i))(((ej)h)(bk))) (((((al)f)(dm))((ci)g))(((eh)j)(bk)))
(((((ag)i)(cl))((df)k))(((bh)j)(em)))
(((((ag)i)(cl))((df)k))(((eh)j)(bm))) (((((cg)i)(al))((df)k))(((bh)j)(em)))
(((((ag)i)(cl))((df)k))(((bj)h)(em))) (((((ag)i)(cl))((dk)f))(((bh)j)(em))) (((((ai)g)(cl))((df)k))(((bh)j)(em)))
(((((ag)i)(cl))((df)k))(((ej)h)(bm))) (((((ag)i)(cl))((dk)f))(((eh)j)(bm))) (((((ai)g)(cl))((df)k))(((eh)j)(bm))) (((((cg)i)(al))((df)k))(((bj)h)(em))) (((((cg)i)(al))((dk)f))(((bh)j)(em))) (((((ci)g)(al))((df)k))(((bh)j)(em)))
(((((ag)i)(dk))((cf)l))(((bh)j)(em)))
(((((ag)i)(dk))((cf)l))(((eh)j)(bm))) (((((dg)i)(ak))((cf)l))(((bh)j)(em)))
(((((ag)i)(dk))((cf)l))(((bh)m)(ej))) (((((ag)k)(di))((cf)l))(((bh)j)(em)))
(((((ag)k)(di))((cf)l))(((eh)j)(bm))) (((((dg)i)(ak))((cf)l))(((bh)m)(ej)))
(((((ag)i)(cl))((df)k))(((bh)m)(ej))) (((((ag)l)(ci))((df)k))(((bh)j)(em)))
(((((ag)l)(ci))((df)k))(((bh)m)(ej)))
(((((ag)l)(ci))((df)k))(((eh)j)(bm))) (((((cg)i)(al))((df)k))(((bh)m)(ej)))
(((((ag)i)(cl))((df)k))(((bm)h)(ej))) (((((ag)i)(cl))((dk)f))(((bh)m)(ej))) (((((ag)l)(ci))((df)k))(((bj)h)(em))) (((((ag)l)(ci))((dk)f))(((bh)j)(em))) (((((ai)g)(cl))((df)k))(((bh)m)(ej))) (((((al)g)(ci))((df)k))(((bh)j)(em)))
(((((ag)l)(ci))((df)k))(((bm)h)(ej))) (((((ag)l)(ci))((dk)f))(((bh)m)(ej))) (((((al)g)(ci))((df)k))(((bh)m)(ej)))
(((((ag)l)(ci))((df)k))(((ej)h)(bm))) (((((ag)l)(ci))((dk)f))(((eh)j)(bm))) (((((al)g)(ci))((df)k))(((eh)j)(bm))) (((((cg)i)(al))((df)k))(((bm)h)(ej))) (((((cg)i)(al))((dk)f))(((bh)m)(ej))) (((((ci)g)(al))((df)k))(((bh)m)(ej)))
(((((ag)l)(cm))((df)i))(((bh)j)(ek)))
(((((ag)l)(cm))((df)i))(((bh)k)(ej)))
(((((ag)l)(cm))((df)i))(((bj)h)(ek))) (((((ag)l)(cm))((di)f))(((bh)j)(ek))) (((((al)g)(cm))((df)i))(((bh)j)(ek)))
(((((ag)l)(cm))((df)i))(((bk)h)(ej))) (((((ag)l)(cm))((di)f))(((bh)k)(ej))) (((((al)g)(cm))((df)i))(((bh)k)(ej)))
(((((ag)l)(cm))((df)i))(((eh)j)(bk)))
(((((ag)l)(cm))((df)i))(((ej)h)(bk))) (((((ag)l)(cm))((di)f))(((eh)j)(bk))) (((((al)g)(cm))((df)i))(((eh)j)(bk)))
(((((ag)l)(cm))((di)f))(((bj)h)(ek))) (((((al)g)(cm))((df)i))(((bj)h)(ek))) (((((al)g)(cm))((di)f))(((bh)j)(ek)))
(((((ag)l)(cm))((di)f))(((bk)h)(ej))) (((((al)g)(cm))((df)i))(((bk)h)(ej))) (((((al)g)(cm))((di)f))(((bh)k)(ej)))
(((((ag)l)(cm))((di)f))(((ej)h)(bk))) (((((al)g)(cm))((df)i))(((ej)h)(bk))) (((((al)g)(cm))((di)f))(((eh)j)(bk)))
(((((af)i)(ck))((dg)l))(((bj)h)(em))) (((((af)i)(ck))((dl)g))(((bh)j)(em))) (((((ai)f)(ck))((dg)l))(((bh)j)(em)))
(((((af)i)(ck))((dg)l))(((ej)h)(bm))) (((((af)i)(ck))((dl)g))(((eh)j)(bm))) (((((ai)f)(ck))((dg)l))(((eh)j)(bm))) (((((cf)i)(ak))((dg)l))(((bj)h)(em))) (((((cf)i)(ak))((dl)g))(((bh)j)(em))) (((((ci)f)(ak))((dg)l))(((bh)j)(em)))
(((((af)i)(ck))((dl)g))(((bj)h)(em))) (((((ai)f)(ck))((dg)l))(((bj)h)(em))) (((((ai)f)(ck))((dl)g))(((bh)j)(em)))
(((((af)i)(ck))((dl)g))(((ej)h)(bm))) (((((ai)f)(ck))((dg)l))(((ej)h)(bm))) (((((ai)f)(ck))((dl)g))(((eh)j)(bm))) (((((cf)i)(ak))((dl)g))(((bj)h)(em))) (((((ci)f)(ak))((dg)l))(((bj)h)(em))) (((((ci)f)(ak))((dl)g))(((bh)j)(em)))
(((((af)i)(cl))((dm)g))(((bj)h)(ek))) (((((ai)f)(cl))((dg)m))(((bj)h)(ek))) (((((ai)f)(cl))((dm)g))(((bh)j)(ek)))
(((((af)i)(cl))((dm)g))(((bk)h)(ej))) (((((af)l)(ci))((dm)g))(((bj)h)(ek))) (((((ai)f)(cl))((dg)m))(((bk)h)(ej))) (((((ai)f)(cl))((dm)g))(((bh)k)(ej))) (((((al)f)(ci))((dg)m))(((bj)h)(ek))) (((((al)f)(ci))((dm)g))(((bh)j)(ek)))
(((((af)i)(cl))((dk)g))(((bj)h)(em))) (((((ai)f)(cl))((dg)k))(((bj)h)(em))) (((((ai)f)(cl))((dk)g))(((bh)j)(em)))
(((((af)i)(cl))((dk)g))(((ej)h)(bm))) (((((ai)f)(cl))((dg)k))(((ej)h)(bm))) (((((ai)f)(cl))((dk)g))(((eh)j)(bm))) (((((cf)i)(al))((dk)g))(((bj)h)(em))) (((((ci)f)(al))((dg)k))(((bj)h)(em))) (((((ci)f)(al))((dk)g))(((bh)j)(em)))
(((((af)i)(dk))((cg)l))(((bj)h)(em))) (((((af)i)(dk))((cl)g))(((bh)j)(em))) (((((ai)f)(dk))((cg)l))(((bh)j)(em)))
(((((af)i)(dk))((cg)l))(((ej)h)(bm))) (((((af)i)(dk))((cl)g))(((eh)j)(bm))) (((((ai)f)(dk))((cg)l))(((eh)j)(bm))) (((((df)i)(ak))((cg)l))(((bj)h)(em))) (((((df)i)(ak))((cl)g))(((bh)j)(em))) (((((di)f)(ak))((cg)l))(((bh)j)(em)))
(((((af)i)(dk))((cl)g))(((bj)h)(em))) (((((ai)f)(dk))((cg)l))(((bj)h)(em))) (((((ai)f)(dk))((cl)g))(((bh)j)(em)))
(((((af)i)(dk))((cl)g))(((ej)h)(bm))) (((((ai)f)(dk))((cg)l))(((ej)h)(bm))) (((((ai)f)(dk))((cl)g))(((eh)j)(bm))) (((((df)i)(ak))((cl)g))(((bj)h)(em))) (((((di)f)(ak))((cg)l))(((bj)h)(em))) (((((di)f)(ak))((cl)g))(((bh)j)(em)))
(((((af)i)(dk))((eg)l))(((bj)h)(cm))) (((((af)i)(dk))((el)g))(((bh)j)(cm))) (((((ai)f)(dk))((eg)l))(((bh)j)(cm)))
(((((af)i)(dk))((eg)l))(((cj)h)(bm))) (((((af)i)(dk))((el)g))(((ch)j)(bm))) (((((ai)f)(dk))((eg)l))(((ch)j)(bm))) (((((df)i)(ak))((eg)l))(((bj)h)(cm))) (((((df)i)(ak))((el)g))(((bh)j)(cm))) (((((di)f)(ak))((eg)l))(((bh)j)(cm)))
(((((af)i)(dk))((el)g))(((bj)h)(cm))) (((((ai)f)(dk))((eg)l))(((bj)h)(cm))) (((((ai)f)(dk))((el)g))(((bh)j)(cm)))
(((((af)i)(dk))((el)g))(((cj)h)(bm))) (((((ai)f)(dk))((eg)l))(((cj)h)(bm))) (((((ai)f)(dk))((el)g))(((ch)j)(bm))) (((((df)i)(ak))((el)g))(((bj)h)(cm))) (((((di)f)(ak))((eg)l))(((bj)h)(cm))) (((((di)f)(ak))((el)g))(((bh)j)(cm)))
(((((af)i)(dl))((ck)g))(((bj)h)(em))) (((((ai)f)(dl))((cg)k))(((bj)h)(em))) (((((ai)f)(dl))((ck)g))(((bh)j)(em)))
(((((af)i)(dl))((ck)g))(((ej)h)(bm))) (((((ai)f)(dl))((cg)k))(((ej)h)(bm))) (((((ai)f)(dl))((ck)g))(((eh)j)(bm))) (((((df)i)(al))((ck)g))(((bj)h)(em))) (((((di)f)(al))((cg)k))(((bj)h)(em))) (((((di)f)(al))((ck)g))(((bh)j)(em)))
(((((ag)i)(cl))((dk)f))(((bj)h)(em))) (((((ai)g)(cl))((df)k))(((bj)h)(em))) (((((ai)g)(cl))((dk)f))(((bh)j)(em)))
(((((ag)i)(cl))((dk)f))(((ej)h)(bm))) (((((ai)g)(cl))((df)k))(((ej)h)(bm))) (((((ai)g)(cl))((dk)f))(((eh)j)(bm))) (((((cg)i)(al))((dk)f))(((bj)h)(em))) (((((ci)g)(al))((df)k))(((bj)h)(em))) (((((ci)g)(al))((dk)f))(((bh)j)(em)))
(((((ag)i)(dk))((cf)l))(((bj)h)(em))) (((((ag)i)(dk))((cl)f))(((bh)j)(em))) (((((ai)g)(dk))((cf)l))(((bh)j)(em)))
(((((ag)i)(dk))((cf)l))(((ej)h)(bm))) (((((ag)i)(dk))((cl)f))(((eh)j)(bm))) (((((ai)g)(dk))((cf)l))(((eh)j)(bm))) (((((dg)i)(ak))((cf)l))(((bj)h)(em))) (((((dg)i)(ak))((cl)f))(((bh)j)(em))) (((((di)g)(ak))((cf)l))(((bh)j)(em)))
(((((ag)i)(dk))((cl)f))(((bj)h)(em))) (((((ai)g)(dk))((cf)l))(((bj)h)(em))) (((((ai)g)(dk))((cl)f))(((bh)j)(em)))
(((((ag)i)(dk))((cl)f))(((ej)h)(bm))) (((((ai)g)(dk))((cf)l))(((ej)h)(bm))) (((((ai)g)(dk))((cl)f))(((eh)j)(bm))) (((((dg)i)(ak))((cl)f))(((bj)h)(em))) (((((di)g)(ak))((cf)l))(((bj)h)(em))) (((((di)g)(ak))((cl)f))(((bh)j)(em)))
(((((af)i)(ck))((dg)l))(((bm)h)(ej))) (((((af)i)(ck))((dl)g))(((bh)m)(ej))) (((((af)k)(ci))((dg)l))(((bj)h)(em))) (((((af)k)(ci))((dl)g))(((bh)j)(em))) (((((ai)f)(ck))((dg)l))(((bh)m)(ej))) (((((ak)f)(ci))((dg)l))(((bh)j)(em)))
(((((af)k)(ci))((dg)l))(((bm)h)(ej))) (((((af)k)(ci))((dl)g))(((bh)m)(ej))) (((((ak)f)(ci))((dg)l))(((bh)m)(ej)))
(((((af)k)(ci))((dg)l))(((ej)h)(bm))) (((((af)k)(ci))((dl)g))(((eh)j)(bm))) (((((ak)f)(ci))((dg)l))(((eh)j)(bm))) (((((cf)i)(ak))((dg)l))(((bm)h)(ej))) (((((cf)i)(ak))((dl)g))(((bh)m)(ej))) (((((ci)f)(ak))((dg)l))(((bh)m)(ej)))
(((((af)i)(ck))((dl)g))(((bm)h)(ej))) (((((af)k)(ci))((dl)g))(((bj)h)(em))) (((((ai)f)(ck))((dg)l))(((bm)h)(ej))) (((((ai)f)(ck))((dl)g))(((bh)m)(ej))) (((((ak)f)(ci))((dg)l))(((bj)h)(em))) (((((ak)f)(ci))((dl)g))(((bh)j)(em)))
(((((af)k)(ci))((dl)g))(((bm)h)(ej))) (((((ak)f)(ci))((dg)l))(((bm)h)(ej))) (((((ak)f)(ci))((dl)g))(((bh)m)(ej)))
(((((af)k)(ci))((dl)g))(((ej)h)(bm))) (((((ak)f)(ci))((dg)l))(((ej)h)(bm))) (((((ak)f)(ci))((dl)g))(((eh)j)(bm))) (((((cf)i)(ak))((dl)g))(((bm)h)(ej))) (((((ci)f)(ak))((dg)l))(((bm)h)(ej))) (((((ci)f)(ak))((dl)g))(((bh)m)(ej)))
(((((af)i)(dk))((cg)l))(((bm)h)(ej))) (((((af)i)(dk))((cl)g))(((bh)m)(ej))) (((((af)k)(di))((cg)l))(((bj)h)(em))) (((((af)k)(di))((cl)g))(((bh)j)(em))) (((((ai)f)(dk))((cg)l))(((bh)m)(ej))) (((((ak)f)(di))((cg)l))(((bh)j)(em)))
(((((af)k)(di))((cg)l))(((ej)h)(bm))) (((((af)k)(di))((cl)g))(((eh)j)(bm))) (((((ak)f)(di))((cg)l))(((eh)j)(bm))) (((((df)i)(ak))((cg)l))(((bm)h)(ej))) (((((df)i)(ak))((cl)g))(((bh)m)(ej))) (((((di)f)(ak))((cg)l))(((bh)m)(ej)))
(((((af)i)(dk))((cl)g))(((bm)h)(ej))) (((((af)k)(di))((cl)g))(((bj)h)(em))) (((((ai)f)(dk))((cg)l))(((bm)h)(ej))) (((((ai)f)(dk))((cl)g))(((bh)m)(ej))) (((((ak)f)(di))((cg)l))(((bj)h)(em))) (((((ak)f)(di))((cl)g))(((bh)j)(em)))
(((((af)k)(di))((cl)g))(((ej)h)(bm))) (((((ak)f)(di))((cg)l))(((ej)h)(bm))) (((((ak)f)(di))((cl)g))(((eh)j)(bm))) (((((df)i)(ak))((cl)g))(((bm)h)(ej))) (((((di)f)(ak))((cg)l))(((bm)h)(ej))) (((((di)f)(ak))((cl)g))(((bh)m)(ej)))
(((((af)i)(dk))((eg)l))(((bm)h)(cj))) (((((af)i)(dk))((el)g))(((bh)m)(cj))) (((((af)k)(di))((eg)l))(((bj)h)(cm))) (((((af)k)(di))((el)g))(((bh)j)(cm))) (((((ai)f)(dk))((eg)l))(((bh)m)(cj))) (((((ak)f)(di))((eg)l))(((bh)j)(cm)))
(((((af)k)(di))((eg)l))(((cj)h)(bm))) (((((af)k)(di))((el)g))(((ch)j)(bm))) (((((ak)f)(di))((eg)l))(((ch)j)(bm))) (((((df)i)(ak))((eg)l))(((bm)h)(cj))) (((((df)i)(ak))((el)g))(((bh)m)(cj))) (((((di)f)(ak))((eg)l))(((bh)m)(cj)))
(((((af)i)(dk))((el)g))(((bm)h)(cj))) (((((af)k)(di))((el)g))(((bj)h)(cm))) (((((ai)f)(dk))((eg)l))(((bm)h)(cj))) (((((ai)f)(dk))((el)g))(((bh)m)(cj))) (((((ak)f)(di))((eg)l))(((bj)h)(cm))) (((((ak)f)(di))((el)g))(((bh)j)(cm)))
(((((af)k)(di))((el)g))(((cj)h)(bm))) (((((ak)f)(di))((eg)l))(((cj)h)(bm))) (((((ak)f)(di))((el)g))(((ch)j)(bm))) (((((df)i)(ak))((el)g))(((bm)h)(cj))) (((((di)f)(ak))((eg)l))(((bm)h)(cj))) (((((di)f)(ak))((el)g))(((bh)m)(cj)))
(((((ag)i)(dk))((cf)l))(((bm)h)(ej))) (((((ag)i)(dk))((cl)f))(((bh)m)(ej))) (((((ag)k)(di))((cf)l))(((bj)h)(em))) (((((ag)k)(di))((cl)f))(((bh)j)(em))) (((((ai)g)(dk))((cf)l))(((bh)m)(ej))) (((((ak)g)(di))((cf)l))(((bh)j)(em)))
(((((ag)k)(di))((cf)l))(((ej)h)(bm))) (((((ag)k)(di))((cl)f))(((eh)j)(bm))) (((((ak)g)(di))((cf)l))(((eh)j)(bm))) (((((dg)i)(ak))((cf)l))(((bm)h)(ej))) (((((dg)i)(ak))((cl)f))(((bh)m)(ej))) (((((di)g)(ak))((cf)l))(((bh)m)(ej)))
(((((ag)i)(dk))((cl)f))(((bm)h)(ej))) (((((ag)k)(di))((cl)f))(((bj)h)(em))) (((((ai)g)(dk))((cf)l))(((bm)h)(ej))) (((((ai)g)(dk))((cl)f))(((bh)m)(ej))) (((((ak)g)(di))((cf)l))(((bj)h)(em))) (((((ak)g)(di))((cl)f))(((bh)j)(em)))
(((((ag)k)(di))((cl)f))(((ej)h)(bm))) (((((ak)g)(di))((cf)l))(((ej)h)(bm))) (((((ak)g)(di))((cl)f))(((eh)j)(bm))) (((((dg)i)(ak))((cl)f))(((bm)h)(ej))) (((((di)g)(ak))((cf)l))(((bm)h)(ej))) (((((di)g)(ak))((cl)f))(((bh)m)(ej)))
(((((af)l)(ci))((dm)g))(((bk)h)(ej))) (((((al)f)(ci))((dg)m))(((bk)h)(ej))) (((((al)f)(ci))((dm)g))(((bh)k)(ej)))
(((((af)i)(cl))((dk)g))(((bm)h)(ej))) (((((af)l)(ci))((dk)g))(((bj)h)(em))) (((((ai)f)(cl))((dg)k))(((bm)h)(ej))) (((((ai)f)(cl))((dk)g))(((bh)m)(ej))) (((((al)f)(ci))((dg)k))(((bj)h)(em))) (((((al)f)(ci))((dk)g))(((bh)j)(em)))
(((((af)l)(ci))((dk)g))(((bm)h)(ej))) (((((al)f)(ci))((dg)k))(((bm)h)(ej))) (((((al)f)(ci))((dk)g))(((bh)m)(ej)))
(((((af)l)(ci))((dk)g))(((ej)h)(bm))) (((((al)f)(ci))((dg)k))(((ej)h)(bm))) (((((al)f)(ci))((dk)g))(((eh)j)(bm))) (((((cf)i)(al))((dk)g))(((bm)h)(ej))) (((((ci)f)(al))((dg)k))(((bm)h)(ej))) (((((ci)f)(al))((dk)g))(((bh)m)(ej)))
(((((af)i)(dl))((ck)g))(((bm)h)(ej))) (((((af)l)(di))((ck)g))(((bj)h)(em))) (((((ai)f)(dl))((cg)k))(((bm)h)(ej))) (((((ai)f)(dl))((ck)g))(((bh)m)(ej))) (((((al)f)(di))((cg)k))(((bj)h)(em))) (((((al)f)(di))((ck)g))(((bh)j)(em)))
(((((af)l)(di))((ck)g))(((bm)h)(ej))) (((((al)f)(di))((cg)k))(((bm)h)(ej))) (((((al)f)(di))((ck)g))(((bh)m)(ej)))
(((((af)l)(di))((ck)g))(((ej)h)(bm))) (((((al)f)(di))((cg)k))(((ej)h)(bm))) (((((al)f)(di))((ck)g))(((eh)j)(bm))) (((((df)i)(al))((ck)g))(((bm)h)(ej))) (((((di)f)(al))((cg)k))(((bm)h)(ej))) (((((di)f)(al))((ck)g))(((bh)m)(ej)))
(((((ag)i)(cl))((dk)f))(((bm)h)(ej))) (((((ag)l)(ci))((dk)f))(((bj)h)(em))) (((((ai)g)(cl))((df)k))(((bm)h)(ej))) (((((ai)g)(cl))((dk)f))(((bh)m)(ej))) (((((al)g)(ci))((df)k))(((bj)h)(em))) (((((al)g)(ci))((dk)f))(((bh)j)(em)))
(((((ag)l)(ci))((dk)f))(((bm)h)(ej))) (((((al)g)(ci))((df)k))(((bm)h)(ej))) (((((al)g)(ci))((dk)f))(((bh)m)(ej)))
(((((ag)l)(ci))((dk)f))(((ej)h)(bm))) (((((al)g)(ci))((df)k))(((ej)h)(bm))) (((((al)g)(ci))((dk)f))(((eh)j)(bm))) (((((cg)i)(al))((dk)f))(((bm)h)(ej))) (((((ci)g)(al))((df)k))(((bm)h)(ej))) (((((ci)g)(al))((dk)f))(((bh)m)(ej)))
(((((cf)i)(ak))((dg)l))(((eh)j)(bm)))
(((((af)i)(cl))((dg)m))(((eh)j)(bk))) (((((cf)i)(al))((dg)m))(((bh)j)(ek)))
(((((af)l)(ci))((dg)m))(((eh)j)(bk))) (((((cf)i)(al))((dg)m))(((bh)k)(ej)))
(((((af)i)(cl))((dg)m))(((ej)h)(bk))) (((((af)i)(cl))((dm)g))(((eh)j)(bk))) (((((ai)f)(cl))((dg)m))(((eh)j)(bk))) (((((cf)i)(al))((dg)m))(((bj)h)(ek))) (((((cf)i)(al))((dm)g))(((bh)j)(ek))) (((((ci)f)(al))((dg)m))(((bh)j)(ek)))
(((((af)l)(ci))((dg)m))(((ej)h)(bk))) (((((af)l)(ci))((dm)g))(((eh)j)(bk))) (((((al)f)(ci))((dg)m))(((eh)j)(bk))) (((((cf)i)(al))((dg)m))(((bk)h)(ej))) (((((cf)i)(al))((dm)g))(((bh)k)(ej))) (((((ci)f)(al))((dg)m))(((bh)k)(ej)))
(((((cg)l)(ak))((dh)i))(((bf)j)(em)))
(((((cg)l)(ak))((dh)i))(((bf)m)(ej)))
(((((cg)l)(ak))((dh)i))(((ef)j)(bm)))
(((((cg)l)(ak))((dh)i))(((bj)f)(em))) (((((cg)l)(ak))((di)h))(((bf)j)(em))) (((((cl)g)(ak))((dh)i))(((bf)j)(em)))
(((((cg)l)(ak))((dh)i))(((bm)f)(ej))) (((((cg)l)(ak))((di)h))(((bf)m)(ej))) (((((cl)g)(ak))((dh)i))(((bf)m)(ej)))
(((((cg)l)(ak))((dh)i))(((ej)f)(bm))) (((((cg)l)(ak))((di)h))(((ef)j)(bm))) (((((cl)g)(ak))((dh)i))(((ef)j)(bm)))
(((((cf)i)(ak))((dg)l))(((ej)h)(bm))) (((((cf)i)(ak))((dl)g))(((eh)j)(bm))) (((((ci)f)(ak))((dg)l))(((eh)j)(bm)))
(((((cf)i)(ak))((dl)g))(((ej)h)(bm))) (((((ci)f)(ak))((dg)l))(((ej)h)(bm))) (((((ci)f)(ak))((dl)g))(((eh)j)(bm)))
(((((af)i)(cl))((dm)g))(((ej)h)(bk))) (((((ai)f)(cl))((dg)m))(((ej)h)(bk))) (((((ai)f)(cl))((dm)g))(((eh)j)(bk))) (((((cf)i)(al))((dm)g))(((bj)h)(ek))) (((((ci)f)(al))((dg)m))(((bj)h)(ek))) (((((ci)f)(al))((dm)g))(((bh)j)(ek)))
(((((af)l)(ci))((dm)g))(((ej)h)(bk))) (((((al)f)(ci))((dg)m))(((ej)h)(bk))) (((((al)f)(ci))((dm)g))(((eh)j)(bk))) (((((cf)i)(al))((dm)g))(((bk)h)(ej))) (((((ci)f)(al))((dg)m))(((bk)h)(ej))) (((((ci)f)(al))((dm)g))(((bh)k)(ej)))
(((((cg)l)(ak))((di)h))(((bj)f)(em))) (((((cl)g)(ak))((dh)i))(((bj)f)(em))) (((((cl)g)(ak))((di)h))(((bf)j)(em)))
(((((cg)l)(ak))((di)h))(((bm)f)(ej))) (((((cl)g)(ak))((dh)i))(((bm)f)(ej))) (((((cl)g)(ak))((di)h))(((bf)m)(ej)))
(((((cg)l)(ak))((di)h))(((ej)f)(bm))) (((((cl)g)(ak))((dh)i))(((ej)f)(bm))) (((((cl)g)(ak))((di)h))(((ef)j)(bm)))
(((((df)i)(ak))((cg)l))(((eh)j)(bm)))
(((((df)i)(ak))((eg)l))(((ch)j)(bm)))
(((((df)i)(al))((cg)k))(((eh)j)(bm)))
(((((df)i)(al))((cg)k))(((ej)h)(bm))) (((((df)i)(al))((ck)g))(((eh)j)(bm))) (((((di)f)(al))((cg)k))(((eh)j)(bm)))
(((((df)i)(el))((ag)k))(((bh)j)(cm)))
(((((df)i)(el))((ag)k))(((bh)m)(cj)))
(((((df)i)(el))((ag)k))(((ch)j)(bm)))
(((((df)i)(el))((ag)k))(((bj)h)(cm))) (((((df)i)(el))((ak)g))(((bh)j)(cm))) (((((di)f)(el))((ag)k))(((bh)j)(cm)))
(((((df)i)(el))((ag)k))(((bm)h)(cj))) (((((df)i)(el))((ak)g))(((bh)m)(cj))) (((((di)f)(el))((ag)k))(((bh)m)(cj)))
(((((df)i)(el))((ag)k))(((cj)h)(bm))) (((((df)i)(el))((ak)g))(((ch)j)(bm))) (((((di)f)(el))((ag)k))(((ch)j)(bm)))
(((((df)l)(ak))((eg)i))(((bh)j)(cm)))
(((((df)l)(ak))((eg)i))(((bh)m)(cj)))
(((((df)l)(ak))((eg)i))(((ch)j)(bm)))
(((((df)l)(ak))((eg)i))(((bj)h)(cm))) (((((df)l)(ak))((ei)g))(((bh)j)(cm))) (((((dl)f)(ak))((eg)i))(((bh)j)(cm)))
(((((df)l)(ak))((eg)i))(((bm)h)(cj))) (((((df)l)(ak))((ei)g))(((bh)m)(cj))) (((((dl)f)(ak))((eg)i))(((bh)m)(cj)))
(((((df)l)(ak))((eg)i))(((cj)h)(bm))) (((((df)l)(ak))((ei)g))(((ch)j)(bm))) (((((dl)f)(ak))((eg)i))(((ch)j)(bm)))
(((((df)l)(ci))((ag)m))(((bh)j)(ek)))
(((((df)l)(ci))((ag)m))(((bh)k)(ej)))
(((((df)l)(ci))((ag)m))(((bj)h)(ek))) (((((df)l)(ci))((am)g))(((bh)j)(ek))) (((((dl)f)(ci))((ag)m))(((bh)j)(ek)))
(((((df)l)(ci))((ag)m))(((bk)h)(ej))) (((((df)l)(ci))((am)g))(((bh)k)(ej))) (((((dl)f)(ci))((ag)m))(((bh)k)(ej)))
(((((df)l)(ci))((ag)m))(((eh)j)(bk)))
(((((df)l)(ci))((ag)m))(((ej)h)(bk))) (((((df)l)(ci))((am)g))(((eh)j)(bk))) (((((dl)f)(ci))((ag)m))(((eh)j)(bk)))
(((((dg)i)(ak))((cf)l))(((eh)j)(bm)))
(((((dg)i)(ek))((af)l))(((bh)j)(cm)))
(((((dg)i)(ek))((af)l))(((bh)m)(cj)))
(((((dg)i)(ek))((af)l))(((ch)j)(bm)))
(((((dg)k)(ci))((ah)l))(((bf)j)(em)))
(((((dg)k)(ci))((ah)l))(((bf)m)(ej)))
(((((dg)k)(ci))((ah)l))(((ef)j)(bm)))
(((((df)i)(ak))((cg)l))(((ej)h)(bm))) (((((df)i)(ak))((cl)g))(((eh)j)(bm))) (((((di)f)(ak))((cg)l))(((eh)j)(bm)))
(((((df)i)(ak))((cl)g))(((ej)h)(bm))) (((((di)f)(ak))((cg)l))(((ej)h)(bm))) (((((di)f)(ak))((cl)g))(((eh)j)(bm)))
(((((df)i)(ak))((eg)l))(((cj)h)(bm))) (((((df)i)(ak))((el)g))(((ch)j)(bm))) (((((di)f)(ak))((eg)l))(((ch)j)(bm)))
(((((df)i)(ak))((el)g))(((cj)h)(bm))) (((((di)f)(ak))((eg)l))(((cj)h)(bm))) (((((di)f)(ak))((el)g))(((ch)j)(bm)))
(((((df)i)(al))((ck)g))(((ej)h)(bm))) (((((di)f)(al))((cg)k))(((ej)h)(bm))) (((((di)f)(al))((ck)g))(((eh)j)(bm)))
(((((df)i)(el))((ak)g))(((bj)h)(cm))) (((((di)f)(el))((ag)k))(((bj)h)(cm))) (((((di)f)(el))((ak)g))(((bh)j)(cm)))
(((((df)i)(el))((ak)g))(((bm)h)(cj))) (((((di)f)(el))((ag)k))(((bm)h)(cj))) (((((di)f)(el))((ak)g))(((bh)m)(cj)))
(((((df)i)(el))((ak)g))(((cj)h)(bm))) (((((di)f)(el))((ag)k))(((cj)h)(bm))) (((((di)f)(el))((ak)g))(((ch)j)(bm)))
(((((dg)i)(ak))((cf)l))(((ej)h)(bm))) (((((dg)i)(ak))((cl)f))(((eh)j)(bm))) (((((di)g)(ak))((cf)l))(((eh)j)(bm)))
(((((dg)i)(ak))((cl)f))(((ej)h)(bm))) (((((di)g)(ak))((cf)l))(((ej)h)(bm))) (((((di)g)(ak))((cl)f))(((eh)j)(bm)))
(((((dg)i)(ek))((af)l))(((bj)h)(cm))) (((((dg)i)(ek))((al)f))(((bh)j)(cm))) (((((di)g)(ek))((af)l))(((bh)j)(cm)))
(((((dg)i)(ek))((af)l))(((bm)h)(cj))) (((((dg)i)(ek))((al)f))(((bh)m)(cj))) (((((di)g)(ek))((af)l))(((bh)m)(cj)))
(((((dg)i)(ek))((af)l))(((cj)h)(bm))) (((((dg)i)(ek))((al)f))(((ch)j)(bm))) (((((di)g)(ek))((af)l))(((ch)j)(bm)))
(((((dg)i)(ek))((al)f))(((bj)h)(cm))) (((((di)g)(ek))((af)l))(((bj)h)(cm))) (((((di)g)(ek))((al)f))(((bh)j)(cm)))
(((((dg)i)(ek))((al)f))(((bm)h)(cj))) (((((di)g)(ek))((af)l))(((bm)h)(cj))) (((((di)g)(ek))((al)f))(((bh)m)(cj)))
(((((dg)i)(ek))((al)f))(((cj)h)(bm))) (((((di)g)(ek))((af)l))(((cj)h)(bm))) (((((di)g)(ek))((al)f))(((ch)j)(bm)))
(((((dg)k)(ci))((ah)l))(((bj)f)(em))) (((((dg)k)(ci))((al)h))(((bf)j)(em))) (((((dk)g)(ci))((ah)l))(((bf)j)(em)))
(((((dg)k)(ci))((ah)l))(((bm)f)(ej))) (((((dg)k)(ci))((al)h))(((bf)m)(ej))) (((((dk)g)(ci))((ah)l))(((bf)m)(ej)))
(((((dg)k)(ci))((ah)l))(((ej)f)(bm))) (((((dg)k)(ci))((al)h))(((ef)j)(bm))) (((((dk)g)(ci))((ah)l))(((ef)j)(bm)))
(((((dg)k)(ci))((al)h))(((bj)f)(em))) (((((dk)g)(ci))((ah)l))(((bj)f)(em))) (((((dk)g)(ci))((al)h))(((bf)j)(em)))
(((((dg)k)(ci))((al)h))(((bm)f)(ej))) (((((dk)g)(ci))((ah)l))(((bm)f)(ej))) (((((dk)g)(ci))((al)h))(((bf)m)(ej)))
(((((dg)k)(ci))((al)h))(((ej)f)(bm))) (((((dk)g)(ci))((ah)l))(((ej)f)(bm))) (((((dk)g)(ci))((al)h))(((ef)j)(bm)))
(((((df)l)(ak))((ei)g))(((bj)h)(cm))) (((((dl)f)(ak))((eg)i))(((bj)h)(cm))) (((((dl)f)(ak))((ei)g))(((bh)j)(cm)))
(((((df)l)(ak))((ei)g))(((bm)h)(cj))) (((((dl)f)(ak))((eg)i))(((bm)h)(cj))) (((((dl)f)(ak))((ei)g))(((bh)m)(cj)))
(((((df)l)(ak))((ei)g))(((cj)h)(bm))) (((((dl)f)(ak))((eg)i))(((cj)h)(bm))) (((((dl)f)(ak))((ei)g))(((ch)j)(bm)))
(((((df)l)(ci))((am)g))(((bj)h)(ek))) (((((dl)f)(ci))((ag)m))(((bj)h)(ek))) (((((dl)f)(ci))((am)g))(((bh)j)(ek)))
(((((df)l)(ci))((am)g))(((bk)h)(ej))) (((((dl)f)(ci))((ag)m))(((bk)h)(ej))) (((((dl)f)(ci))((am)g))(((bh)k)(ej)))
(((((df)l)(ci))((am)g))(((ej)h)(bk))) (((((dl)f)(ci))((ag)m))(((ej)h)(bk))) (((((dl)f)(ci))((am)g))(((eh)j)(bk)))
```

#### `gridTriplesWide25.txt`

```text
0 22 176
0 22 177
0 22 184
0 22 185
0 26 47
0 26 70
0 27 46
0 27 47
0 27 69
0 27 70
0 31 44
0 31 67
0 32 42
0 32 44
0 32 65
0 32 67
0 40 116
0 43 115
0 43 116
0 63 116
0 66 115
0 66 116
0 102 149
0 102 150
0 102 181
0 102 182
0 104 146
0 104 147
0 104 165
0 104 166
0 141 176
0 141 184
0 146 171
0 149 170
0 165 171
0 170 181
1 3 46
1 3 69
1 9 42
1 9 65
1 11 176
1 11 184
1 21 176
1 21 177
1 21 184
1 21 185
1 22 175
1 22 183
1 25 46
1 25 47
1 25 69
1 25 70
1 26 45
1 26 68
1 27 45
1 27 68
1 30 42
1 30 44
1 30 65
1 30 67
1 31 41
1 31 64
1 32 41
1 32 64
1 39 115
1 39 116
1 40 78
1 40 114
1 43 114
1 62 115
1 62 116
1 63 78
1 63 114
1 66 114
1 80 149
1 80 181
1 82 146
1 82 165
1 101 149
1 101 150
1 101 181
1 101 182
1 102 148
1 102 180
1 103 146
1 103 147
1 103 165
1 103 166
1 104 145
1 104 164
2 19 47
2 19 70
2 20 46
2 20 47
2 20 69
2 20 70
2 40 100
2 40 135
2 42 97
2 42 134
2 43 99
2 43 100
2 44 96
2 44 97
2 46 123
2 63 100
2 63 135
2 65 97
2 65 134
2 66 99
2 66 100
2 67 96
2 67 97
2 69 123
3 18 46
3 18 47
3 18 69
3 18 70
3 19 45
3 19 68
3 20 45
3 20 68
3 39 99
3 39 100
3 40 74
3 40 98
3 41 96
3 41 97
3 42 72
3 42 95
3 43 98
3 44 95
3 62 99
3 62 100
3 63 74
3 63 98
3 64 96
3 64 97
3 65 72
3 65 95
3 66 98
3 67 95
4 34 194
4 35 193
4 37 156
4 38 155
4 57 140
4 58 139
4 58 191
4 60 133
4 61 132
4 61 188
4 118 153
4 119 152
4 121 130
4 122 129
4 122 169
5 15 193
5 17 155
5 33 194
5 35 192
5 36 156
5 38 154
5 49 139
5 49 191
5 51 132
5 51 188
5 56 140
5 58 138
5 59 133
5 61 131
5 88 152
5 90 129
5 90 169
5 117 153
5 119 151
5 120 130
5 122 128
6 34 156
6 35 155
6 37 153
6 38 152
6 57 133
6 58 132
6 58 188
6 60 130
6 61 129
6 61 169
7 15 155
7 17 152
7 33 156
7 35 154
7 36 153
7 38 151
7 49 132
7 49 188
7 51 129
7 51 169
7 56 133
7 58 131
7 59 130
7 61 128
8 19 44
8 19 67
8 20 42
8 20 44
8 20 65
8 20 67
8 40 97
8 40 134
8 42 123
8 43 96
8 43 97
8 63 97
8 63 134
8 65 123
8 66 96
8 66 97
9 18 42
9 18 44
9 18 65
9 18 67
9 19 41
9 19 64
9 20 41
9 20 64
9 39 96
9 39 97
9 40 72
9 40 95
9 43 95
9 62 96
9 62 97
9 63 72
9 63 95
9 66 95
10 19 177
10 19 185
10 20 176
10 20 177
10 20 184
10 20 185
10 96 150
10 96 182
10 97 149
10 97 150
10 97 181
10 97 182
10 99 147
10 99 166
10 100 146
10 100 147
10 100 165
10 100 166
10 123 176
10 123 184
10 134 149
10 134 181
10 135 146
10 135 165
11 18 176
11 18 177
11 18 184
11 18 185
11 19 175
11 19 183
11 20 175
11 20 183
11 72 149
11 72 181
11 74 146
11 74 165
11 95 149
11 95 150
11 95 181
11 95 182
11 96 148
11 96 180
11 97 148
11 97 180
11 98 146
11 98 147
11 98 165
11 98 166
11 99 145
11 99 164
11 100 145
11 100 164
12 35 197
12 38 162
12 55 139
12 55 191
12 110 132
12 110 188
12 112 129
12 112 169
12 119 161
12 143 196
12 144 160
12 158 174
12 163 190
12 168 179
12 178 187
13 15 196
13 17 160
13 33 197
13 35 195
13 36 162
13 38 159
13 53 190
13 54 139
13 54 191
13 55 189
13 88 158
13 92 187
13 94 168
13 109 132
13 109 188
13 110 186
13 111 129
13 111 169
13 112 167
13 117 161
13 119 157
14 24 197
14 28 194
14 29 156
14 106 162
14 108 161
14 113 153
14 125 193
14 127 155
14 137 152
14 142 196
14 158 173
14 160 172
15 23 197
15 24 195
15 28 192
15 29 154
15 76 152
15 84 160
15 86 158
15 105 162
15 106 159
15 107 161
15 108 157
15 113 151
16 24 162
16 28 156
16 29 153
16 106 161
16 125 155
16 127 152
16 142 160
16 158 172
17 23 162
17 24 159
17 28 154
17 29 151
17 84 158
17 105 161
17 106 157
18 21 177
18 21 185
18 22 175
18 22 183
18 25 47
18 25 70
18 27 45
18 27 68
18 30 44
18 30 67
18 32 41
18 32 64
18 39 116
18 40 78
18 43 78
18 43 114
18 62 116
18 63 78
18 66 78
18 66 114
18 80 149
18 80 150
18 80 181
18 80 182
18 82 146
18 82 147
18 82 165
18 82 166
18 101 150
18 101 182
18 102 148
18 102 180
18 103 147
18 103 166
18 104 145
18 104 164
18 141 175
18 141 183
18 145 171
18 148 170
18 164 171
18 170 180
19 39 78
19 43 77
19 62 78
19 66 77
19 79 150
19 79 182
19 80 148
19 80 180
19 81 147
19 81 166
19 82 145
19 82 164
20 21 175
20 21 183
20 25 45
20 25 68
20 30 41
20 30 64
20 39 78
20 39 114
20 40 77
20 43 77
20 62 78
20 62 114
20 63 77
20 66 77
20 79 149
20 79 150
20 79 181
20 79 182
20 80 148
20 80 180
20 81 146
20 81 147
20 81 165
20 81 166
20 82 145
20 82 164
20 101 148
20 101 180
20 103 145
20 103 164
21 72 149
21 72 150
21 72 181
21 72 182
21 74 146
21 74 147
21 74 165
21 74 166
21 95 150
21 95 182
21 97 148
21 97 180
21 98 147
21 98 166
21 100 145
21 100 164
21 123 175
21 123 183
21 134 148
21 134 180
21 135 145
21 135 164
22 71 149
22 71 150
22 71 181
22 71 182
22 72 148
22 72 180
22 73 146
22 73 147
22 73 165
22 73 166
22 74 145
22 74 164
22 95 148
22 95 180
22 98 145
22 98 164
23 53 139
23 53 191
23 54 140
23 55 138
23 88 161
23 92 132
23 92 188
23 94 129
23 94 169
23 109 133
23 110 131
23 111 130
23 112 128
23 143 195
23 144 159
23 157 174
23 163 189
23 167 179
23 178 186
24 52 139
24 52 191
24 53 189
24 54 138
24 87 161
24 88 157
24 91 132
24 91 188
24 92 186
24 93 129
24 93 169
24 94 167
24 109 131
24 111 128
25 39 100
25 39 135
25 40 74
25 41 97
25 41 134
25 42 72
25 43 74
25 43 98
25 44 72
25 44 95
25 45 123
25 62 100
25 62 135
25 63 74
25 64 97
25 64 134
25 65 72
25 66 74
25 66 98
25 67 72
25 67 95
25 68 123
26 39 74
26 41 72
26 43 73
26 44 71
26 62 74
26 64 72
26 66 73
26 67 71
27 39 74
27 39 98
27 40 73
27 41 72
27 41 95
27 42 71
27 43 73
27 44 71
27 62 74
27 62 98
27 63 73
27 64 72
27 64 95
27 65 71
27 66 73
27 67 71
28 48 140
28 49 138
28 50 133
28 51 131
28 87 153
28 88 151
28 89 130
28 90 128
29 48 133
29 49 131
29 50 130
29 51 128
30 39 97
30 39 134
30 40 72
30 41 123
30 43 72
30 43 95
30 62 97
30 62 134
30 63 72
30 64 123
30 66 72
30 66 95
31 39 72
31 43 71
31 62 72
31 66 71
32 39 72
32 39 95
32 40 71
32 43 71
32 62 72
32 62 95
32 63 71
32 66 71
33 76 153
33 84 162
33 86 161
33 124 193
33 125 192
33 126 155
33 127 154
33 136 152
33 137 151
33 142 195
33 157 173
33 159 172
34 75 153
34 124 192
34 126 154
34 136 151
35 75 152
35 76 151
35 83 162
35 84 159
35 85 161
35 86 157
36 84 161
36 124 155
36 125 154
36 126 152
36 127 151
36 142 159
36 157 172
37 124 154
37 126 151
38 83 161
38 84 157
39 114 123
40 77 123
48 113 130
48 125 139
48 125 191
48 127 132
48 127 188
48 129 137
48 137 169
49 76 129
49 76 169
49 113 128
49 124 190
49 125 189
49 126 187
49 127 186
49 136 168
49 137 167
50 125 132
50 125 188
50 127 129
50 127 169
51 124 187
51 125 186
51 126 168
51 127 167
52 106 132
52 106 188
52 108 129
52 108 169
52 142 190
52 168 173
52 172 187
53 84 187
53 86 168
53 105 132
53 105 188
53 106 186
53 107 129
53 107 169
53 108 167
54 84 132
54 84 188
54 86 129
54 86 169
54 105 133
54 106 131
54 107 130
54 108 128
54 142 189
54 167 173
54 172 186
55 83 132
55 83 188
55 84 186
55 85 129
55 85 169
55 86 167
55 105 131
55 107 128
56 76 130
56 124 139
56 124 191
56 125 138
56 126 132
56 126 188
56 127 131
56 128 137
56 129 136
56 136 169
57 75 130
57 124 138
57 126 131
57 128 136
58 75 129
58 75 169
58 76 128
58 124 189
58 126 186
58 136 167
59 124 132
59 124 188
59 125 131
59 126 129
59 126 169
59 127 128
60 124 131
60 126 128
61 124 186
61 126 167
62 114 123
63 77 123
71 102 146
71 102 147
71 102 165
71 102 166
71 141 149
71 141 181
71 146 170
71 165 170
72 80 146
72 80 165
72 101 146
72 101 147
72 101 165
72 101 166
72 102 145
72 102 164
73 141 146
73 141 165
79 96 147
79 96 166
79 97 146
79 97 147
79 97 165
79 97 166
79 123 149
79 123 181
79 134 146
79 134 165
80 95 146
80 95 147
80 95 165
80 95 166
80 96 145
80 96 164
80 97 145
80 97 164
81 123 146
81 123 165
83 110 129
83 110 169
83 143 160
83 144 158
83 163 187
83 168 178
84 92 168
84 109 129
84 109 169
84 110 167
85 143 158
85 163 168
87 125 152
87 142 158
89 125 129
89 125 169
90 124 168
90 125 167
91 106 129
91 106 169
91 142 187
91 168 172
92 105 129
92 105 169
92 106 167
93 142 168
95 101 147
95 101 166
95 102 145
95 102 164
95 141 148
95 141 180
95 145 170
95 164 170
97 101 145
97 101 164
98 141 145
98 141 164
101 123 148
101 123 180
101 134 145
101 134 164
103 123 145
103 123 164
105 109 130
105 110 128
105 143 159
105 144 157
105 163 186
105 167 178
106 109 128
107 143 157
107 163 167
109 142 186
109 167 172
111 142 167
117 124 152
117 125 151
117 142 157
118 124 151
120 124 129
120 124 169
120 125 128
121 124 128
122 124 167
```
