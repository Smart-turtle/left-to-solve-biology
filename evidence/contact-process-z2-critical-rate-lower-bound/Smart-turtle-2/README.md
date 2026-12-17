# A signed certificate at 0.398504678 for the square lattice contact process

For the [LTS problem](https://lefttosolve.com/biology/p/contact-process-z2-critical-rate-lower-bound), with recovery rate one and infection rate $\lambda$ **per occupied nearest neighbor**, I obtain

$$
\frac{199252339}{500000000}=0.398504678\ \le\ \lambda_c(\mathbb Z^2)\ \le\ 1 .
$$

The new result is the lower endpoint. It improves the stated lower endpoint of [my #1093](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1093) by $749/2500000000$, and also exceeds that calculation's unrounded threshold of about 0.39850437841292. The upper endpoint is classical. I include a reduction to the one-dimensional Holley–Liggett bound below. The exact critical value remains open.

## Method and attribution

I use the stationary LP approach of [Cho](https://arxiv.org/abs/2505.13609) and the finite family, encoding and exterior deletion policies of [mrcoven94's #639](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/639) via #1093. See the [original program](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/32965dd34fb3f6d35602ef58af4f94ac3dbb623f/evidence/contact-process-z2-critical-rate-lower-bound/mrcoven94-5/run.py) and its [explanation](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/32965dd34fb3f6d35602ef58af4f94ac3dbb623f/evidence/contact-process-z2-critical-rate-lower-bound/mrcoven94-5/README.md), including contributions credited there and in #603, #577, #474, #415, #408, #369, #330, #235 and #108.

I solve for new multipliers directly at $P/Q=199252339/500000000$. I keep the two integer coefficient arrays independent of the rate during accumulation and combine them at each destination in arbitrary precision before taking signs. This permits a much larger denominator and multiplier scale. The resulting strict inequality needs only the elementary box constraints on hit probabilities. It also avoids an estimate of the change of the stationary equations between rates. The calculation has two parts, a fallible numerical generator and an exact integer check. Only the latter establishes the claim.

## Invariant law and finite equations

Use independent recovery clocks and directed arrow clocks at rates 1 and $\lambda$. A site is occupied if reached from an initial occupied site by a time path along arrows without crossing a recovery. For any finite target $A$ and time interval of length $t$, the expected count of reversed paths of $m$ arrows ignoring recoveries is at most $|A|(4\lambda t)^m/m!$. This follows by summing over the choices of neighbors and integrating the ordered arrow times. Almost surely the finite-time backward ancestry is finite.

Start with all sites occupied at time $-t$ and observe at zero in the same clock realization. The configurations decrease as $t$ increases. Their limit is invariant by time homogeneity and finite-time dependence on finitely many initial sites. It dominates every invariant law by the same coupling. It is invariant under translations and the eight square symmetries. Reversing time and the arrows gives the one-site density as the survival probability from one site, first for finite time and then in the limit. Adding arrows gives monotonicity in $\lambda$.

Suppose this law has density $\rho>0$ at the target rate. For the random occupied set $\eta$ put $v(A)=\Pr(A\cap\eta\ne\varnothing)/\rho$. We have $v(\varnothing)=0$, $v(\{x\})=1$, and $1\le v(A)\le |A|$ for nonempty $A$. The rate of losing the last occupied site in $A$ equals the rate of entering $A$ when empty. After division by $\rho$ this reads

$$
 D(A)=\sum_{x\in A}\big(v(A)-v(A\setminus\{x\})\big)
      =\frac{P}{Q} B(A),\quad
 B(A)=\sum_{\substack{x\in A,\ y\notin A\\y\sim x}}
      \big(v(A\cup\{y\})-v(A)\big).
$$

The second sum includes each directed edge into $A$. A site adjacent to two members of $A$ contributes twice. Equal geometric classes have equal $v$.

## Classical upper endpoint

For completeness, project a process started at the origin by $(x,y)\mapsto x+y$. While a level is occupied choose one representative there, for instance the lexicographically first occupied site. Couple a process on $\mathbb Z$ below the occupied levels. On each level occupied by the smaller process use the representative's recovery to remove that level from the smaller process, even if other sites remain. Use the representative's two outgoing arrows in each direction to add the neighboring level when absent in the smaller process, even if the target site was already occupied in the larger process. No other events change the smaller process. These rules use representatives from just before each event. They preserve containment and give rates $1$ and $2\lambda$ per occupied neighbor on the line, because the selected clocks have those conditional rates regardless of the representatives. Both processes are nonexplosive from one site by comparison with a linear pure birth process. The line has critical rate at most $2$ in this convention by Holley and Liggett, see [Konno, *Lecture Notes on Interacting Particle Systems*, Ch. 1](https://www.math.kobe-u.ac.jp/publications/rlm03.pdf#page=9). Thus every $\lambda>1$ gives survival in the plane.

## Eliminating exterior variables

For each exterior destination $X$, first aggregate the signed arrow weights from all incoming rows into one integer $z_X$. The program chooses $r$ disjoint nonempty groups $G_i\subseteq X$, with $1\le r\le4$ and at least one group a singleton. Every set in the sum below is an interior class. Define

$$
 W(X)=\sum_{\varnothing\ne J\subseteq [r]}(-1)^{|J|+1}
 v\!\left(X\setminus\bigcup_{i\in J}G_i\right).
$$

Pointwise inclusion-exclusion gives $v(X)-W(X)=(-1)^{r+1}u_X$ where $u_X$ is the probability of hitting every group and missing the remainder, divided by $\rho$. To see the identity, a hit in the remainder makes every hit indicator one. If the remainder is missed, let $T$ index the groups hit. In the difference $v(X)-W(X)$ the indicator for deletion of $J$ is $1-\mathbf 1_{T\subseteq J}$, with sign $(-1)^{|J|}$ and including $J=\varnothing$. The constant terms cancel. The remaining sum $-\sum_{J\supseteq T}(-1)^{|J|}$ is zero unless $T=[r]$, when it equals $(-1)^{r+1}$. The singleton implies $0\le u_X\le1$. Thus an upper bound on the error $z_X(v(X)-W(X))$ is $\max(0,(-1)^{r+1}z_X)$. Let $E_0$ be the sum of these bounds.

The default pair omits two different sites if two admissible single deletions exist. Otherwise one deletion omits the unique removable site and the other keeps a proper subset containing it. Disjointness of the removed groups follows. For a one-group replacement the single deletion is used on its own. Other policies specify disjoint groups by position. The code tests disjointness, sizes, lookup success and valid indices, with explicit singleton groups for the three- and four-group formulas. The compressed data specify choices only. The proof works for every such valid choice.

## Signed dual and contradiction

For each nonempty representative $A$ take the integer multiplier $h_A$ returned by `search`. Expand the sum of $-h_A D(A)$ into an array $L$, and independently expand $h_A B(A)$ using $W$ for every exterior term into $G$. These are `loss` and `net` in `verify`. For example the diagonal terms are $-|A|h_A$ and $-d(A)h_A$ where $d(A)$ is the directed boundary size. The empty coordinate contributes zero. Set $R_A=QL_A+PG_A$. Then

$$
 0=\sum_A h_A(-QD(A)+PB(A))
 \le PE_0+\sum_{A\ne\varnothing}R_Av(A)
 \le PE_0+\sum_{A\ne\varnothing}\max(R_A,|A|R_A)=U.
$$

In particular both signs of $R_A$ are covered. The last expression is the dual objective using the upper box constraints for positive residuals and lower box constraints for negative residuals. This is a finite rational certificate. Each deleted-group inequality also follows by summing nonnegative finite cylinder probabilities. The strict sign $U<0$ is checked by the program. It contradicts positive density at $P/Q$ and proves the lower bound by monotonicity.

## Reproduction and safety of the check

Run `python -I run.py` with Python 3.12 and NumPy 2.2.6, assertions enabled. The last line is the interval in rational strings. The default output specifies the window and vector compactly by their construction to stay within the output limit. For the full table, use `python -I run.py --dual > dual.txt` outside the output cap. After the two header lines each row gives the class code, $h_A$, $d(A)$, $L_A$ and $G_A$. The final JSON line is unchanged.

* The window starts at the singleton, successively adjoins nearest neighbors to size 14 under a span sum bound 10 and $4|A|+6\operatorname{diam}_2(A)\le84$, then closes under deletion. Sort by size, then by the canonical code. Translate coordinate minima to zero and minimize over square symmetries. In orientation of width $w$, the code is $w2^{56}$ plus the bit mask with bits $x+wy$. The empty class has code zero. Full keys are compared even in the hashed lookup.
* An exterior extension has width plus height at most 13. The smaller dimension is at most 6. The respective mask capacities in bits are 12, 22, 30, 36, 40 and 42. The disjoint ranges for the widths fit together with the interior labels below $2^{43}$. The checked 21-bit local source number fills the rest of a 64-bit sorting key. A source index in the compact tables uses 16 low bits and eight high bits. The construction keeps every repetition and uses indexed addition when destinations repeat.
* The solver runs 38 preconditioned iterations in binary64, scales by $2^{52}$ and rounds to integers. A change in numerical arithmetic may change the candidate. All residuals are rebuilt from the returned integers by a fresh check. No convergence or rounding estimate is used in the inequality.
* Write $M=14$ and $H=\sum|h_A|$ computed with Python integers. The check $4MH<2^{63}$ bounds the diagonal, every individual gathered sum, and the degree-weighted absolute mass of any level. Before updating level $k$ it checks the previous maximum absolute value of either array plus $k$ times the absolute level mass and $c$ times its degree-weighted absolute mass. Here $c=15$ through level 3 and $c=7$ thereafter, with four-group formulas excluded above level 3. A replacement with $r$ groups has $2^r-1$ terms. This bounds all partial sums including repeated destinations. Error charges are summed over disjoint arrow groups. All products by $P,Q$ in the final combination and the running objective use Python integers.

A local expanded run gave 3,214,445 nonempty representatives, 30,417,875 deletions, 83,557,626 directed additions and 17,781,955 distinct exterior classes. The numbers of one-, two-, three- and four-group replacements were 9,559, 17,704,047, 68,315 and 34, respectively. I obtained $H=69104341045427297$, a maximum checked accumulation bound of $1996001256884667900<2^{63}$, $E_0=8756$, $PE_0=1744653480284$, and

$$
 U=-60006106443611293.
$$

As a separate local check I reconstructed all deletions and arrows directly from the emitted masks in C++ and compared both coefficient arrays row by row using 128-bit arithmetic. The submitted Python program runs on its own and recomputes the certificate.
