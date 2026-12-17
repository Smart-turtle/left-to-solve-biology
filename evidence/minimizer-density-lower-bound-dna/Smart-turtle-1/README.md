# Forward sampling at width 18 fails to attain the necklace bound

For width 18 and $k=1$, every forward selector on a uniform four-letter
alphabet pays for at least **28,934,516,530** of the $4^{19}$
contexts. The necklace bound counts 28,934,516,524. This is an
unrestricted obstruction to equality at a parameter satisfying
$k\equiv1\pmod w$. The supplied selector pays for **28934619224** contexts,
so the interval certified here for the **minimum** density is

$$
\left[\frac{14467258265}{137438953472},\ \frac{28934619224}{274877906944}\right].
$$

The upper endpoint reduces to 3616827403/34359738368. The gap in counts is 102694.
The exact optimum remains open. These are mathematical statements
about uniform strings. No claim about measurements on genomes is made.

This addresses one parameter pair of the [LTS question](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna).
The lower-bound conjecture of interest is the **attainability**
conjecture in Section 5.1 of [Kille et al.](https://doi.org/10.1093/bioinformatics/btae736).
The necklace lower bound itself holds. An earlier
[certificate at width 16 by bjquinn](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/518)
already refutes universal attainability. Here the context length is the
different prime 19. The proof also yields an infinite family at multiples
of 19. For the earlier prime 17, see also
[bjquinn's draft](https://github.com/bjquinn/left-to-solve-biology/blob/5844d4738cd9e0905bc86d82d96616606e94a27e/main.tex).
It uses a separate enlarged-range obstruction for widths closest to
the context length. Section 5 below uses the ordinary range only.

## Replay

Run `python -I -B run.py` using Python 3.12. Only the standard library
is needed. `f(window)` is the explicit upper-bound selector. Two
separate checks in the program certify the lower and upper endpoints.
All arithmetic affecting the answer is integral or rational, so there
is no rounding allowance. The embedded XZ streams are a bitmap,
a list of signed integer clauses, and an offset table. Hashes detect
transcription errors. The proof depends on the checks after decoding,
independently of the search, compression heuristics and hashes. The
interval encloses the minimum over all forward selectors at $(18,1)$.
The explicit selector attains the upper endpoint. The lower endpoint
follows from infeasibility of a system of necessary 0-1 linear
inequalities. No optimality of the supplied table is assumed.

## 1. A binary obstruction suffices

For a length-19 circular word, hide site $h$ and read $U_h$ starting
at $h+1$, wrapping around until all 18 other symbols have been read.
With offsets in $0,\ldots,17$, the selected site is

$$
s_h=h+1+f(U_h)\pmod {19}.
$$

The advance $J_h=1+f(U_{h+1})-f(U_h)$ lies between 0 and 18 by
forwardness and the range of the offsets. A charge is exactly a
positive advance. The windows here are exactly the prefix and suffix
of the rotation beginning at $h+1$.

Since 19 is prime, a nonconstant word has 19 distinct rotations.
Advances sum to 19 around it, forcing at least two charges. If there
are exactly two, the selected site changes exactly twice modulo 19,
visiting just two distinct sites. A hole can never select itself.
Consequently, whenever one of the two selected sites is hidden the
other one must be selected.

Sections 2 and 3 show that no binary forward selector can have just
two charges on every nonconstant class. Restrict any selector on $q$
letters to an unordered pair of letters. It is still forward, and some
class on that pair costs at least three charges. This class uses **both**
letters, so the classes obtained from distinct pairs are disjoint.
The $q$ constant words each pay once. We obtain the following lower
bound on the number of charged contexts for any $q\ge2$.

$$
q+2\frac{q^{19}-q}{19}+\binom q2.
$$

Putting $q=4$ proves the stated lower endpoint. This argument places
no restriction on how the selector uses letter identities.

## 2. Necessary binary inequalities

Assume a binary selector is forward and tight on every class. Read
strings as binary integers with the **first symbol least significant**.
Each signed row stands for the inequality that the sum of its literals
is at least one. Positive $i$ denotes the binary variable $x_i$ and
negative $-i$ denotes $1-x_i$. The empty row contradicts feasibility.

* For every 18-bit word $u$, let $Z(u,j)$ with index $17u+j$ mean
  $f(u)\ge j$ for $1\le j\le17$. Set $Z(u,0)=1$ and $Z(u,18)=0$
  as constants.
* Set $H=17\cdot2^{18}$. For each nonconstant circle write $X_h$
  for the rotation starting at the hidden site $h$. Let $R_h$ with
  index $H+1+X_h$ mean that site $h$ is selected at some hole.
  A pointed word identifies a unique class and a unique point in it,
  so these indices never conflate sites. We have $U_h=X_h\!\gg\!1$.

The generator `inequalities` uses the following implications, split
into clauses with boundary tautologies omitted.

1. For all windows and $2\le j\le17$ impose
   $Z(u,j)\Rightarrow Z(u,j-1)$.
2. At each hole of a nonconstant class and $2\le j\le17$ impose
   $Z(U_h,j)\Rightarrow Z(U_{h+1},j-1)$ by forwardness.
3. At the same hole and for $0\le j\le17$, put
   $p=(h+1+j)\bmod 19$. Impose
   $Z(U_h,j)\land\neg Z(U_h,j+1)\Rightarrow R_p$.
4. For the same $h,j,p$ impose
   $R_h\land R_p\Rightarrow Z(U_h,j)\land\neg Z(U_h,j+1)$.
   The two-site observation in Section 1 proves this implication.

Only necessity is used. Each rotation contributes 16 rows of type 2,
18 of type 3 and 34 of type 4. Thus there are
$16\cdot 2^{18}+68(2^{19}-2)=39,845,752$ base rows. The program
generates type 1 in increasing window and threshold order. It then
visits classes by their least rotation as an integer, advancing the
hole by one each time. At each hole type 2 precedes types 3 and 4,
with the latter interleaved in increasing $j$.

## 3. The contradiction

The bitmap retains 152,526 base inequalities. Omitting other necessary
conditions can only relax the problem. The second stream contains
4,579 additions ending with the empty clause. For every addition, the
program temporarily falsifies all its literals and propagates units
from retained and previously proved clauses. A clause with all but
one literal false forces its remaining literal. An all-false clause
or two opposite assignments prove a contradiction. This proves the
addition by reverse unit propagation (RUP). Temporary assignments are
then cleared before the new clause becomes available.

For binary clauses the checker stores both implications. In longer
clauses it watches two literals, replacing a false watch by any other
nonfalse literal if possible. When replacement fails every literal
except the other watch is false, which justifies the force or conflict.
Watch movements only permute a clause. No row can justify itself.
The final contradiction has no temporary assumptions. Induction over
the additions now excludes every feasible solution of the retained
binary inequalities.

## 4. A four-letter upper bound

Mark all occurrences of the smallest letter in each 18-letter
window, using $A<C<G<T$. Read the mask with bit zero first and use
the byte at that index in `OFFSETS`. There is no requirement to
select a marked position. The SHA-256 digest of the decoded table is
`3bac89e5d7f077901442af3f93e5a1cefd2dfb20ae14986047846c29fd6bd341`.

For a full length-19 context mark all occurrences of its global
minimum. A mask of weight $r>0$ represents exactly
$\sum_{b=0}^3 b^{19-r}$ contexts, with $0^0=1$. Indeed there is
one choice of least letter for each possible number $b$ of larger
letters, and each unmarked site independently takes a larger letter.
If both window restrictions are nonempty, they give the exact two
indices used by the selector. If only the first site is marked, the
prefix selects offset zero and any suffix choice gives a positive
advance. If only the last site is marked, the suffix selects offset
17 and any prefix choice gives a positive advance. The program checks
these entries. No other mask can lose its minimum.

Thus the loop over the $2^{19}-1$ nonempty masks checks forwardness
and the charge indicator for every one of the $4^{19}$ strings. It
also checks their total multiplicity. This proves the upper endpoint
directly, including cases where the two window minima differ.

## 5. Consequence at multiples of 19

Write $B_q(n,w)$ for the necklace bound in counts. For any $t\ge1$,
$n=19t$, $\lceil n/2\rceil\le w\le18t$ and $k=n-w$, the same binary
certificate implies at least

$$
B_q(n,w)+\binom q2 q^{t-1}
$$

charged contexts. This corollary uses the spacing argument of
[PR 594](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/594)
with the new prime. The additional pairs for $t>1$ need not satisfy
the congruence in the conjecture.

For completeness, a circle of least period $p$ has $p$ distinct
rotations. Over these $p$ steps the offsets telescope and the
advances sum to $p$. Each is at most $w$, so the circle pays at
least $\lceil p/w\rceil$. Summing this quantity once per class
defines $B_q(n,w)$.

Fix a pair of letters and a common spacer $D$ of length $t-1$. Replace
each binary symbol $x_i$ by $x_iD$, using the pair as the two symbols.
At a hole on $x_i$ the visible $19t-1$ symbols depend only on the
18 visible binary symbols. If the output there is $a_i$, define a
binary selector by $\lfloor a_i/t\rfloor$. Its range is $0,\ldots,17$
because $w\le18t$. The advances during the $t$ steps to the next
variable site sum to $t+a_{i+1}-a_i\ge0$. Taking floors shows that
the binary selector is forward. A zero sum implies zero binary
advance, so each positive binary advance needs a charge in its own
disjoint interval of $t$ steps.

The binary contradiction forces a nonconstant circle with at least
three such advances. The expanded circle has exactly one nonconstant
residue class modulo $t$. A period must therefore be a multiple of
$t$, and primality of 19 forces full period $19t$. Its necklace
requirement is just two. The varying class recovers the pair and the
following spacer, even up to rotation. There is no overlap among the
$\binom q2 q^{t-1}$ families. Summing the excesses proves the claim.

## Discovery and credit

The two-site binary formulation follows [PR 518](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/518).
I generated the length-19 instance separately and used Glucose through
[PySAT](https://github.com/pysathq/pysat). I traced propagation reasons
backwards and reduced the retained assumptions, rechecking the final
derivation from scratch. The minimum-mask approach is related to
[PR 477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477)
and [PR 886](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/886).
I used CaDiCaL for a partially tight table, then improved weighted
charges by moving an offset and propagating the forward inequalities
it affected. I also optimized whole rotation classes together.
For a fixed starting offset, the cost of the next offset $b$ is the
smaller of the cost at $b+1$ and the minimum cost at offsets at most
$b$ plus the edge's weight, with out-of-range costs infinite. There
is an additional local cost from edges leaving the class. I closed
the circle using the starting offset and combined neighboring classes
by conditioning on their shared offset. These search decisions can
all be discarded once the final table is known.

Prepared for
Smart-turtle with OpenAI Codex (GPT-6). Independent review is pending.
