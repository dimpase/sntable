# Uniform signs in inverses of trailing submatrices of the symmetric-group character table

Research write-up — 4 November 2026

## Overview

For a specific recursive pairing of the irreducible characters and conjugacy classes of $S_n$, every nonempty trailing submatrix of the character table is nonsingular and its inverse is entrywise of one sign. The sign is constant during each outer block of the ordering; it is not, in general, alternating with the number of deleted pairs.

The proof has three ingredients:

1. The ordering produces a forest of partitions and a triangular change of basis governed by Kostka numbers.
2. An elementary-function truncation of a power sum is Schur-positive after multiplication by a prescribed sign.
3. Kostka monotonicity controls all deletions between consecutive complete blocks.

The argument below proves the statement for all $n$. The finite computations described at the end are checks of the formulas, not premises of the proof. The references identify the classical inputs; publication priority for the particular ordering and the resulting theorem is not assessed here.

Sections 2.2–2.5 give direct combinatorial descriptions of the ordering: the rows are ordered lexicographically after suppressing their parts equal to $1$, and the paired column is the cyclic colex predecessor of the conjugate row partition. An equivalent operation replaces a hook in the conjugate diagram by a balanced diagram.

## 1. Notation and the theorem

For a partition $\mu$, let $\ell(\mu)$ be its number of positive parts, $\mu'$ its conjugate, and $m_a(\mu)$ the multiplicity of the part $a$. Put

$$
a_\mu=\prod_{a\geq1}m_a(\mu)!,
\qquad
b_\mu=\prod_{a\geq1}a^{m_a(\mu)},
\qquad
z_\mu=a_\mu b_\mu.
$$

Thus $z_\mu$ is the centralizer order for cycle type $\mu$ in $S_n$.

Let $N=p(n)$, and let

$$
(\lambda_1,\mu_1),\ldots,(\lambda_N,\mu_N)
$$

be the ordered pairs constructed in Section 2. Define

$$
T_{ij}=\chi^{\lambda_i}(\mu_j).
$$

For $0\leq t<N$, let $T_t$ be the trailing submatrix obtained by deleting the first $t$ rows and columns. In particular, $T_0=T$.

**Theorem 1.** Every $T_t$ is nonsingular. For $1\leq t<N$, put $k=\ell(\mu_t)$. Then

$$
(-1)^{n-k+1}T_t^{-1}\geq0
$$

entrywise. Equivalently, if the last deleted pair belongs to the outer block indexed by $r=n-k$, every nonzero entry of $T_t^{-1}$ has sign $(-1)^{r+1}$.

The qualification $t\geq1$ is essential: the inverse of the full character table generally has mixed signs.

## 2. The recursive ordering

Let $\mathcal P(r,k)$ denote the partitions of $r$ into at most $k$ parts, with $\mathcal P(0,k)=\{\varnothing\}$.

The balanced partition $B(r,k)$ is obtained by writing $r=qk+s$, where $0\leq s<k$, and taking $s$ parts $q+1$ and $k-s$ parts $q$, discarding zeros. Thus

$$
B(r,k)=((q+1)^s,q^{k-s}),
$$

where exponents denote repetitions. Equivalently, distribute $r$ boxes as evenly as possible among $k$ rows, allowing empty rows: after padding with zeros to length $k$, all parts differ by at most one. For example,

$$
B(7,2)=(4,3),\qquad B(10,3)=(4,3,3),\qquad B(3,5)=(1,1,1).
$$

If $\delta$ has at most $\ell$ parts, define $L_\ell(\delta)$ by padding $\delta$ with zeros to length $\ell$ and adding $1$ to every part.

Define a list $\mathscr R(r,k)$ of pairs of partitions of $r$ as follows.

- If $r=0$ or $k=1$, the list is empty.
- Otherwise, for $\ell=\min(r,k),\min(r,k)-1,\ldots,2$, append
  $$
  \bigl(B(r,\ell-1),(r-\ell+1,1^{\ell-1})\bigr),
  $$
  followed by
  $$
  \bigl(L_\ell(a),L_\ell(b)\bigr)
  $$
  for all pairs $(a,b)$ in $\mathscr R(r-\ell,\ell)$, in their recursive order.

Let $\mathscr O(r,k)$ be the list consisting of the initial pair

$$
\bigl(B(r,k),(r)\bigr)
$$

followed by $\mathscr R(r,k)$; for $r=0$, use $(\varnothing,\varnothing)$.

To obtain the ordering for $S_n$, process $r=0,1,\ldots,n-1$ and put $k=n-r$. For each $(\delta,\tau)$ in $\mathscr O(r,k)$, append

$$
\lambda=(k,\tau'),
\qquad
\mu=L_k(\delta).
$$

Here $(k,\tau')$ means concatenation of the part $k$ with the parts of $\tau'$. It is a partition because $\tau$ has at most $k$ parts. Notice that

$$
\lambda'=L_k(\tau).
$$

### 2.1. Completeness of the lists

**Lemma 2.** In $\mathscr O(r,k)$, each coordinate separately lists every element of $\mathcal P(r,k)$ exactly once.

**Proof.** For the second coordinate, the initial entry is $(r)$. The block indexed by $\ell$ lists exactly the partitions of length $\ell$: subtracting a full column identifies them with $\mathcal P(r-\ell,\ell)$; the hook in the first pair corresponds to $(r-\ell)$, and the recursive list supplies all the others.

For the first coordinate, use

$$
B(r,\ell)=L_\ell\bigl(B(r-\ell,\ell)\bigr).
$$

The lifted recursive list supplies all partitions of length $\ell$ except $B(r,\ell)$. That omitted partition is supplied either by the initial pair, when $\ell=\min(r,k)$, or by the preceding outer step. The direct pair in the $\ell$-step supplies $B(r,\ell-1)$. This accounts for every partition exactly once. The cases $r=0$ and $k=1$ are immediate. ∎

It follows that the $\lambda_i$ and the $\mu_i$ each run through all partitions of $n$ exactly once. The outer $k$-block consists of all character labels with first part $k$ and all class labels with exactly $k$ parts.

### 2.2. The row order without the paired recursion

For a partition $\lambda\vdash n$, let $\bar\lambda$ be the list obtained by deleting all parts equal to $1$. The list $\bar\lambda$ determines $\lambda$, because the deleted parts are exactly the $n-|\bar\lambda|$ missing ones.

**Proposition (row order).** The recursive construction orders the character labels by the following comparison of their lists $\bar\lambda$:

1. At the first differing position, the larger part comes first.
2. A proper prefix comes before its extensions.
3. The empty list, corresponding to $(1^n)$, comes last.

Thus, apart from the last convention, this is lexicographic order on finite words over the ordered alphabet

$$
n\prec n-1\prec\cdots\prec2.
$$

The prefix convention matters: reversing the usual numerical lexicographic order would reverse the order of prefixes as well, which is not intended here.

**Proof.** The outer loop first orders $\lambda_1=k$ decreasingly. For each fixed $k$, the initial pair gives the hook $(k,1^{n-k})$, so it gives the shortest list with prefix $(k)$. In a recursive step, the direct hook in the second coordinate becomes, after conjugation, the next part $\ell$ followed by ones. Moreover,

$$
(L_\ell(\tau))'=(\ell,\tau').
$$

Consequently, after any chosen prefix, the recursion first gives its completion by ones, then tries the next nonunit part in decreasing order and applies the same rule again. This is exactly the stated prefix-first comparison. The outer case $k=1$ puts the empty list last. ∎

For example, when $n=6$, the lists with the ones removed are

$$
\begin{aligned}
&(6),\ (5),\ (4),\ (4,2),\\
&(3),\ (3,3),\ (3,2),\\
&(2),\ (2,2),\ (2,2,2),\ \varnothing.
\end{aligned}
$$

Restoring the ones gives

$$
\begin{aligned}
&(6),\ (5,1),\ (4,1^2),\ (4,2),\\
&(3,1^3),\ (3,3),\ (3,2,1),\\
&(2,1^4),\ (2,2,1^2),\ (2,2,2),\ (1^6).
\end{aligned}
$$

There is an equivalent tree description. Take all weakly decreasing lists of integers at least $2$ whose sum is at most $n$, including the empty list. Join each list to the lists obtained by appending one admissible part, and arrange children by decreasing appended part. Traverse this tree in preorder, visiting a node before its children, and move the empty root to the end. Complete every visited list with ones to obtain the row labels.

This tree describes the row ordering. It is distinct from the forest on class labels used for the triangular basis in Section 4.

### 2.3. A direct bijection on Young diagrams

Let $\Phi_n(\lambda)$ be the class partition paired with the character partition $\lambda$ by the recursive construction. Put

$$
k=\lambda_1,\qquad \alpha=\lambda'.
$$

The partition $\alpha$ has exactly $k$ parts, and so does $\Phi_n(\lambda)$.

**Proposition (diagram rule).** The paired class partition can be found directly as follows.

- If $\lambda$ is a hook, then
  $$
  \Phi_n(k,1^{n-k})=B(n,k).
  $$
- Otherwise, put $a=\alpha_2$ and
  $$
  t=\#\{i:\alpha_i\geq a\}.
  $$
  Leave the first $a-1$ columns of $\alpha$ fixed. The remaining cells form the hook
  $$
  H=(\alpha_1-a+1,1^{t-1}).
  $$
  Replace $H$ by $B(|H|,t-1)$, keeping the fixed columns in place. The resulting diagram is $\Phi_n(\lambda)$.

For an explicit formula, set

$$
s=\alpha_1-a+t,\qquad \beta=B(s,t-1).
$$

Then

$$
\Phi_n(\lambda)=
(a-1+\beta_1,\ldots,a-1+\beta_{t-1},
a-1,\alpha_{t+1},\ldots,\alpha_k).
$$

Here $a\geq2$, $t\geq2$, and $s\geq t$, so $\beta$ has exactly $t-1$ positive parts. The displayed result is a partition with exactly $k$ positive parts.

**Proof.** The identity $\lambda'=L_k(\tau)$ shows that removing the first column of $\alpha$ gives the second coordinate $\tau$ of the corresponding pair in $\mathscr O(n-k,k)$.

If $\lambda$ is a hook, this $\tau$ is a single row (or empty), so the initial pair gives

$$
\Phi_n(\lambda)=L_k(B(n-k,k))=B(n,k).
$$

Otherwise, every lifted recursive pair adds a common full column to its two coordinates. Stripping these columns from $\tau$ eventually leaves a hook. Since $\alpha_2=a$, exactly $a-1$ columns in total must be stripped from $\alpha$ to leave $H$. The direct pair at that stage replaces the hook of size $s$ and length $t$ by $B(s,t-1)$. Restoring the stripped columns gives precisely the rule above. ∎

For example,

$$
\lambda=(3,3,1,1,1,1),\qquad \alpha=(6,2,2).
$$

Keep the first column of height $3$. To its right is $(5,1,1)$, of size $7$. Replace it by $B(7,2)=(4,3)$ and restore the fixed column. Thus

$$
\Phi_{10}(3,3,1,1,1,1)=(5,4,1).
$$

**Inverse rule.** Let $\mu$ have $k$ parts. If $\mu=B(n,k)$, recover the hook $(k,1^{n-k})$. Otherwise, let $r$ be the length of the maximal initial block of rows of $\mu$ whose lengths differ by at most one. Thus

$$
r=\max\{j:\mu_1-\mu_j\leq1\}<k.
$$

Put $b=\mu_{r+1}$ and

$$
s=\sum_{i=1}^{r}(\mu_i-b).
$$

Leave the first $b$ columns fixed. The cells to their right form the balanced partition $(\mu_1-b,\ldots,\mu_r-b)$ of size $s$. Replace it by the hook $(s-r,1^r)$, and conjugate. Equivalently,

$$
\Phi_n^{-1}(\mu)=
\bigl(b+s-r,(b+1)^r,\mu_{r+2},\ldots,\mu_k\bigr)'.
$$

To check the inverse, in the forward rule the top $t-1$ rows of $\mu$ differ by at most one, while row $t$ has length $a-1$. Since $s\geq t$, the largest part of $B(s,t-1)$ is at least $2$, so $\mu_1-\mu_t\geq2$. Thus the inverse finds exactly $r=t-1$ and $b=a-1$ and restores the same hook. Conversely, for any nonbalanced $\mu$, its defining maximality gives $s\geq r+1$, so the reconstructed hook and partition are valid. This also directly verifies bijectivity.

### 2.4. Conjugation and the cyclic colex predecessor

The diagram rule is a familiar operation from partition generation. Let $\mathcal P_{=k}(n)$ denote the partitions of $n$ into exactly $k$ parts. Order this set colexicographically: compare the reversed tuples

$$
(\alpha_k,\ldots,\alpha_1)
$$

in increasing lexicographic order. Equivalently, at the largest index where two partitions differ, the partition with the smaller part comes first.

Let $C_{n,k}$ denote the cyclic predecessor in this finite ordered set: an element other than the first is sent to its immediate predecessor, and the first is sent to the last. For a singleton set this is the identity.

**Proposition (colex description).** For every $\lambda\vdash n$,

$$
\Phi_n(\lambda)=C_{n,\lambda_1}(\lambda').
$$

**Proof.** The first element of $\mathcal P_{=k}(n)$ is $(n-k+1,1^{k-1})$, and the last is $B(n,k)$. Thus the hook case of Section 2.3 is precisely the cyclic wraparound.

For any other $\alpha$, put $a=\alpha_2$ and let $t$ be the last index with $\alpha_t=a$. To obtain the immediate colex predecessor, the least significant coordinate that can be decreased, while retaining all coordinates to its right, is coordinate $t$: decreasing a coordinate $2,\ldots,t-1$ would violate the partition inequalities. Decrease $\alpha_t$ by one, keep the later coordinates unchanged, and choose the largest possible colex prefix of length $t-1$ with the required sum. This prefix is balanced. Its sum is

$$
S=\alpha_1+(t-2)a+1.
$$

Since

$$
S=(t-1)(a-1)+(\alpha_1-a+t),
$$

that prefix is obtained by adding $a-1$ to every part of $B(\alpha_1-a+t,t-1)$. This is exactly the formula in Section 2.3. ∎

For example, the increasing colex list for $\mathcal P_{=3}(10)$ is

$$
\begin{aligned}
&(8,1,1),\ (7,2,1),\ (6,3,1),\ (5,4,1),\\
&(6,2,2),\ (5,3,2),\ (4,4,2),\ (4,3,3).
\end{aligned}
$$

In particular, $C_{10,3}(6,2,2)=(5,4,1)$, recovering the diagram example. The inverse correspondence can also be written

$$
\Phi_n^{-1}(\mu)=\bigl(C_{n,\ell(\mu)}^{-1}(\mu)\bigr)',
$$

where $C_{n,k}^{-1}$ is the cyclic colex successor.

### 2.5. Column order and relation to the literature

The row description in Section 2.2 and the bijection in Section 2.4 together specify the entire ordering without constructing paired recursive lists:

1. Generate the character labels $\lambda_i$ by the prefix-first rule on their nonunit parts.
2. Put the class label $\mu_i=\Phi_n(\lambda_i)$ beside each row.

To compare two column labels directly, first apply the cyclic colex successor within each label's fixed-length set, conjugate, and then use the row comparison of Section 2.2. In particular, the columns occur in blocks of decreasing length. The colex predecessor describes the pairing within these blocks; it does not assert that the column sequence itself is a colex listing.

The classical ingredients have the following references.

- **Colex generation.** Hindenburg's algorithm for generating partitions with a fixed number of parts is presented as Algorithm H in [Knuth05], §7.2.1.4, p. 38. It generates the increasing colex list. Our operation $C_{n,k}$ reverses a step of that list and adds cyclic wraparound. The official Maple documentation [Maple] specifies the same order and cites Algorithm H. [Peelle14] gives an accessible implementation and its historical attribution.
- **Orders on lists and multisets.** The row rule is lexicographic order on the nonunit parts over the reversed numerical alphabet, with a proper prefix first. In the terminology of [Arndt], §§1–2, this is the multiset extension of subset-lex order, restricted to total weight at most $n$, with the empty multiset moved to the end. This uses the general framework in those sections; it is not an identification with the separate partition representation in §5 of that paper.

These references identify the standard ordering operations. The equalities with the specific recursive character-table pairing are established above. No claim is made here that these sources contain this character-table application, or that the particular application is unpublished.

## 3. Symmetric-function facts

Work in the ring of symmetric functions over $\mathbb Q$, with bases $h_\nu,e_\nu,m_\nu,s_\nu,p_\nu$. Products such as $e_\nu$ mean $\prod_i e_{\nu_i}$.

Use the Hall inner product, so that the Schur basis is orthonormal and

$$
\langle h_\nu,m_\rho\rangle=\delta_{\nu\rho},
\qquad
\langle p_\mu,p_\nu\rangle=z_\mu\delta_{\mu\nu}.
$$

The usual involution $\omega$ is an isometry and satisfies

$$
\omega h_\nu=e_\nu,
\qquad
\omega s_\lambda=s_{\lambda'},
\qquad
\omega p_\mu=(-1)^{n-\ell(\mu)}p_\mu.
$$

In particular, $\omega m_\nu$ is dual to $e_\nu$.

The Frobenius character formula is

$$
p_\mu=\sum_{\lambda\vdash n}\chi^\lambda(\mu)s_\lambda.
$$

For a symmetric function $f$ of degree $n$, write

$$
f(\mu):=\langle f,p_\mu\rangle.
$$

This is evaluation of the corresponding class function on cycle type $\mu$, not substitution of an alphabet into $f$.

We use the following facts about Kostka numbers:

$$
\langle s_\lambda,e_\nu\rangle=K_{\lambda',\nu},
$$

$$
K_{L_\ell(a),L_\ell(b)}=K_{a,b},
$$

and, for the hook $\kappa_\ell=(r-\ell+1,1^{\ell-1})$,

$$
K_{\kappa_\ell,\delta}=\binom{\ell(\delta)-1}{\ell-1}.
$$

The full-column identity follows by multiplying a Schur polynomial in $\ell$ variables by their product. The hook formula follows by choosing the entries below the top-left box in the first column.

We also use Kostka monotonicity: if $\nu$ dominates $\rho$, then

$$
K_{\alpha,\rho}\geq K_{\alpha,\nu}
$$

for every $\alpha$. Consequently,

$$
e_\rho-e_\nu
$$

is Schur-positive. See [Fayers19] for an elementary proof of the monotonicity statement. The other identities are standard; see [Mac95].

### 3.1. Newton expansion and its sign

Newton's identities give

$$
p_m=
\sum_{u=1}^{m}(-1)^{m-u}\frac{m}{u}
\sum_{\substack{a_1+\cdots+a_u=m\\a_i\geq1}}
e_{a_1}\cdots e_{a_u}.
$$

Therefore, if

$$
p_\mu=\sum_{\nu\vdash n}c_\nu(\mu)e_\nu,
$$

then

$$
c_\nu(\mu)=(-1)^{n-\ell(\nu)}b_\nu(\mu),
\qquad b_\nu(\mu)\geq0.
$$

Indeed, all contributions to a given $e_\nu$ have this same sign. A nonzero contribution requires $\nu$ to refine $\mu$, so $\ell(\nu)\geq\ell(\mu)$. If the lengths are equal, only $\nu=\mu$ can occur, and

$$
c_\mu(\mu)=(-1)^{n-\ell(\mu)}b_\mu.
$$

The last $b_\mu$ is the product of the parts defined in Section 1; $b_\nu(\mu)$ denotes a Newton coefficient magnitude.

## 4. The partition forest and its triangular basis

Attach a subset of $\mathcal P(r,k)$ to every pair in $\mathscr O(r,k)$:

- The initial pair receives $\mathcal P(r,k)$.
- The direct pair in the $\ell$-step receives $\mathcal P(r,\ell-1)$.
- A lifted pair receives the lift of its recursively attached set.

Call these sets $\mathcal S_i$. In the outer $k$-block for $S_n$, put

$$
\mathcal A_i=L_k(\mathcal S_i).
$$

The sets are nested or disjoint. For each fixed outer block, they are the descendant sets of a rooted tree on its class labels. The root is the initial balanced label. Every parent precedes its children in the ordering.

An explicit parent rule on $\mathcal P(r,k)$ is useful. The root is $B(r,k)$. For another partition $\delta$, put $\ell=\ell(\delta)$:

- If $\delta=B(r,\ell)$, its parent is $B(r,\ell+1)$.
- Otherwise subtract $1$ from each positive part, discarding zeros, to obtain $\delta^-$. Its parent is
  $$
  L_\ell\bigl(\operatorname{par}_{r-\ell,\ell}(\delta^-)\bigr).
  $$

The recursive parent exists in the second case: otherwise $\delta^-=B(r-\ell,\ell)$, which would make $\delta=B(r,\ell)$.

Equivalently, build the balanced chain

$$
B(r,d)\longrightarrow B(r,d-1)\longrightarrow\cdots\longrightarrow B(r,1),
\qquad d=\min(r,k),
$$

and, for each $\ell\geq2$, attach a lifted copy of the smaller tree on $\mathcal P(r-\ell,\ell)$ by identifying its lifted root with $B(r,\ell)$. This describes the sets and the parent rule by induction, including the one-vertex base cases.

Every child dominates its parent. This is immediate along the balanced chain and is preserved by padding and adding a full column. It remains true after the final outer lift $L_k$.

Let $p(i)$ be the parent index of a nonroot node, and set

$$
\varepsilon_i=
\begin{cases}
1,&i\text{ is a root},\\
-1,&i\text{ is not a root}.
\end{cases}
$$

Define

$$
g_i=
\begin{cases}
e_{\mu_i},&i\text{ is a root},\\
e_{\mu_{p(i)}}-e_{\mu_i},&i\text{ is not a root},
\end{cases}
$$

and

$$
q_i=\varepsilon_i\,\omega\!\left(\sum_{\nu\in\mathcal A_i}m_\nu\right).
$$

The $g_i$ are Schur-positive by Kostka monotonicity. The two bases are dual:

$$
\langle q_i,g_j\rangle=\delta_{ij}.
$$

To see this, the relevant inner product is $\varepsilon_i\varepsilon_j$ times the difference between the indicators that $\mu_j$ and its parent lie in the descendant set $\mathcal A_i$. This difference is $1$ exactly when $i=j$, and otherwise zero. For a root, the absent-parent contribution is defined to be zero.

### 4.1. The Kostka elimination lemma

The following lemma establishes compatibility with the character-row ordering, not just the class-column ordering.

**Lemma 3.** Let $(\delta_i,\tau_i)$ run through $\mathscr O(r,k)$, and set

$$
A_{ij}=K_{\tau_i,\delta_j},
\qquad
H_{ji}=\mathbf1_{\{\delta_j\in\mathcal S_i\}}.
$$

Then $H$ is unit lower triangular, and Gaussian elimination of $A$ without pivoting has upper factor

$$
E H^{\mathsf T},
\qquad E=\operatorname{diag}(1,-1,\ldots,-1).
$$

In particular,

$$
A=V E H^{\mathsf T}
$$

with $V$ unit lower triangular and integral.

**Proof.** The initial row is indexed by $(r)$ and consists entirely of ones. The first pivot, in the balanced column, is $1$. After removing it the residual entries are

$$
K_{\tau,\delta}-K_{\tau,B(r,k)}.
$$

Process lengths $\ell$ in the recursive order. At the beginning of the $\ell$-step, the remaining rows are the partitions of length at most $\ell$, excluding $(r)$; the remaining columns are those of length at most $\ell$, excluding $B(r,\ell)$. The residual entries are

$$
K_{\tau,\delta}-K_{\tau,B(r,\ell)}.
$$

For the hook $\kappa_\ell$, the hook formula makes this row equal to $0$ on columns of length $\ell$ and to $-1$ on shorter columns. The pivot at $B(r,\ell-1)$ is therefore $-1$. Its normalized row is precisely the indicator of $\mathcal P(r,\ell-1)$.

This pivot changes the residual on the shorter columns to

$$
K_{\tau,\delta}-K_{\tau,B(r,\ell-1)}.
$$

For rows of length exactly $\ell$, all these shorter-column entries are zero. On the remaining rows and columns of length $\ell$, remove a full column. The residual becomes

$$
K_{a,b}-K_{a,B(r-\ell,\ell)},
$$

with the initial row and balanced column omitted. This is exactly the smaller Kostka problem after its first pivot. Induction supplies the lifted indicator rows and pivots $-1$ specified by $\mathscr R(r-\ell,\ell)$.

Those rows vanish on all shorter columns, so eliminating them does not change the shorter-column residual. This establishes the invariant for the next value of $\ell$. It also proves that every normalized upper row is the indicator of its attached set. All pivots are $1$ or $-1$, so the lower factor is integral. ∎

### 4.2. The character-table factorization

Define

$$
L_{ij}=\langle s_{\lambda_i},g_j\rangle,
\qquad
U_{ij}=q_i(\mu_j).
$$

Duality gives $s_{\lambda_i}=\sum_a L_{ia}q_a$, and hence

$$
T=LU.
$$

The matrix $L$ is unit lower triangular. Indeed, a $g_j$ in the outer $k$-block is a combination of elementary products with exactly $k$ factors, so its Schur expansion has no partition with first part greater than $k$. This gives the triangularity between outer blocks. Within a block,

$$
\langle s_{(k,\tau')},e_{L_k(\delta)}\rangle=K_{\tau,\delta}.
$$

Changing these elementary products to the parent-difference basis amounts to multiplying the Kostka matrix $A$ of Lemma 3 on the right by $H^{-\mathsf T}E$. The result is the unit lower triangular matrix $V$.

Also, $U$ is upper triangular. By duality with the elementary basis,

$$
U_{ij}=\varepsilon_i\sum_{\nu\in\mathcal A_i}c_\nu(\mu_j).
$$

If row $i$ belongs to a later outer block than column $j$, every $\nu\in\mathcal A_i$ has fewer parts than $\mu_j$, and every summand vanishes. Within the same block, equal-length refinement forces $\nu=\mu_j$; an earlier node does not belong to a later node's descendant set. Thus $U_{ij}=0$ for $i>j$, and

$$
U_{ii}=\varepsilon_i(-1)^{n-\ell(\mu_i)}b_{\mu_i}\neq0.
$$

In addition, $L$ is entrywise nonnegative, and every row of $U$ has the sign of its diagonal entry, allowing zeros. These facts alone do not establish the signs of all trailing inverses; the truncation argument below supplies the needed control of their sums.

### 4.3. Nonsingularity of trailing submatrices

Character orthogonality gives

$$
TZ^{-1}T^{\mathsf T}=I,
\qquad
T^{-1}=Z^{-1}T^{\mathsf T},
\qquad
Z=\operatorname{diag}(z_{\mu_i}).
$$

All leading principal minors of $T$ are nonzero by the LU factorization. The same is true of $T^{-1}$, by the second identity. Jacobi's complementary-minor identity now shows that every trailing principal submatrix $T_t$ is nonsingular.

## 5. Schur positivity of elementary-length truncations

Define a linear projection on homogeneous symmetric functions by

$$
\Pi_d\!\left(\sum_{\nu\vdash n}c_\nu e_\nu\right)
=\sum_{\ell(\nu)\leq d}c_\nu e_\nu.
$$

Here the truncation is by the number of elementary factors. It is not specialization to $d$ variables.

**Theorem 4.** For every $\mu\vdash n$ and $0\leq d<n$, the symmetric function

$$
(-1)^{n-d}\Pi_d(p_\mu)
$$

is Schur-positive.

### 5.1. A polynomial lemma

For integers $m\geq1$ and $0\leq x<m$, put

$$
Q_{m,x}(z)=\sum_{j=0}^{x}\frac{m}{m-j}\binom{x}{j}z^j.
$$

**Lemma 5.** Each $Q=Q_{m,x}$ satisfies

$$
Q(0)=1,
\qquad
a:=Q(-1)=\frac{(-1)^x}{\binom{m-1}{x}},
$$

and

$$
B(z):=\frac{Q(z)-a}{1+z}
$$

has nonnegative coefficients. The class of real polynomials satisfying $Q(0)=1$, $|Q(-1)|\leq1$, and this coefficientwise nonnegativity condition is closed under multiplication.

**Proof.** The evaluation at $-1$ follows from

$$
Q_{m,x}(-1)=m\int_0^1 t^{m-x-1}(t-1)^x\,dt
=\frac{(-1)^x}{\binom{m-1}{x}}.
$$

For coefficientwise positivity, induct on $x$. For $x=0$, $Q=1$ and $B=0$. For $x\geq1$, Pascal's identity gives

$$
Q_{m,x}=Q_{m,x-1}+\frac{m}{m-1}zQ_{m-1,x-1}.
$$

Writing the corresponding decompositions $Q=a+(1+z)B$, one obtains

$$
B_{m,x}=B_{m,x-1}
+\frac{m}{m-1}zB_{m-1,x-1}
+\frac{m}{m-1}a_{m-1,x-1}.
$$

Every nonconstant coefficient is nonnegative by induction. The constant coefficient is $1-a_{m,x}\geq0$.

For multiplicative closure, write $Q_i=a_i+(1+z)B_i$ and $b_i=B_i(0)=1-a_i$. Then

$$
\begin{aligned}
\frac{Q_1Q_2-a_1a_2}{1+z}
={}&1-a_1a_2+(B_1-b_1)+(B_2-b_2)\\
&+(B_1-b_1)(B_2-b_2)+zB_1B_2.
\end{aligned}
$$

All terms on the right have nonnegative coefficients, including the constant $1-a_1a_2$. Also $|a_1a_2|\leq1$. ∎

For any polynomial $Q=a+(1+z)B$ and integer $N\geq1$, cancellation gives

$$
[z^{N-1}]B
=\sum_{j\geq N}(-1)^{j-N}[z^j]Q.
$$

Thus every such alternating tail is nonnegative for a product of the polynomials $Q_{m,x}$.

### 5.2. Tableau proof of Theorem 4

Write $\mu=(m_1,\ldots,m_s)$ and fix a standard Young tableau $A$ of shape $\lambda$. A descent is a label $a$ such that $a+1$ lies in a lower row than $a$.

Split the labels $1,\ldots,n$ into consecutive blocks of lengths $m_1,\ldots,m_s$. Let $x_i$ be the number of descents strictly inside the $i$-th block. Then $0\leq x_i<m_i$.

The vertical-strip Pieri rule says that the coefficient of $s_\lambda$ in $e_{a_1}\cdots e_{a_u}$ counts the standard tableaux for which every non-cut position is a descent, where the cuts are at the partial sums of the composition $(a_1,\ldots,a_u)$. This follows by standardizing each vertical strip in order from its top row to its bottom row.

Inside a block of length $m_i$, a term with $u_i$ elementary factors uses $u_i-1$ internal cuts. All nondescents must be cuts. The remaining choices number

$$
\binom{x_i}{m_i-u_i}.
$$

The coefficient from the Newton expansion in Section 3.1 is $m_i/u_i$, with sign $(-1)^{m_i-u_i}$.

Put

$$
Q_A(z)=\prod_{i=1}^{s}Q_{m_i,x_i}(z),
\qquad N=n-d\geq1.
$$

Setting $j_i=m_i-u_i$, truncation to at most $d$ elementary factors is exactly the condition $\sum_i j_i\geq N$. The contribution of $A$ to the Schur coefficient in Theorem 4 is consequently

$$
\sum_{j\geq N}(-1)^{j-N}[z^j]Q_A(z).
$$

By Lemma 5 this equals the nonnegative coefficient $[z^{N-1}]B_A(z)$ in

$$
Q_A(z)=Q_A(-1)+(1+z)B_A(z).
$$

Summing over all standard tableaux of shape $\lambda$ proves Theorem 4. Although an individual tableau contribution can be rational, their sum is the integer Schur coefficient of the stated symmetric function. ∎

## 6. Interpolation remainders and the sign theorem

Fix a cut $1\leq t<N$. Let $k=\ell(\mu_t)$, so the cut is inside, or at the end of, the outer $k$-block.

For a class partition $\mu$, define

$$
R_{t,\mu}=p_\mu-\sum_{a=1}^{t}q_a(\mu)g_a.
$$

This remainder is expressed entirely in the forest basis. If $p_\mu=\sum_\nu c_\nu(\mu)e_\nu$, then

$$
q_a(\mu)=\varepsilon_a\sum_{\nu\in\mathcal A_a}c_\nu(\mu).
$$

In the product $q_a(\mu)g_a$, the two factors $\varepsilon_a$ cancel. For each fixed $\nu$, summing over its processed ancestors telescopes the differences

$$
e_{\mu_a}-e_{\mu_{p(a)}}.
$$

At a root the absent-parent term means the zero symmetric function, not $e_\varnothing=1$.

All nodes with more than $k$ parts have been processed, and none with fewer than $k$ parts have been processed. For a remaining node $\nu$ of length $k$, let $\rho_t(\nu)$ be its deepest processed ancestor. This ancestor exists because the root of the current block has already been processed. The telescoping identity is therefore

$$
R_{t,\mu}
=\Pi_{k-1}(p_\mu)
+\sum_{\substack{\nu\text{ remaining}\\\ell(\nu)=k}}
c_\nu(\mu)\bigl(e_\nu-e_{\rho_t(\nu)}\bigr).
$$

Multiplying by the desired sign gives

$$
\begin{aligned}
(-1)^{n-k+1}R_{t,\mu}
={}&(-1)^{n-k+1}\Pi_{k-1}(p_\mu)\\
&+\sum_{\substack{\nu\text{ remaining}\\\ell(\nu)=k}}
b_\nu(\mu)\bigl(e_{\rho_t(\nu)}-e_\nu\bigr).
\end{aligned}
$$

The first term is Schur-positive by Theorem 4 with $d=k-1$. Each other term is Schur-positive because $b_\nu(\mu)\geq0$ and $\nu$ dominates its ancestor $\rho_t(\nu)$. Thus

$$
(-1)^{n-k+1}R_{t,\mu}
$$

is Schur-positive.

It remains to identify these coefficients with the trailing inverse. Put $I=\{1,\ldots,t\}$ and $J=\{t+1,\ldots,N\}$, and write

$$
S_t=T_{JJ}-T_{JI}T_{II}^{-1}T_{IJ}.
$$

The LU factorization gives $S_t=L_{JJ}U_{JJ}$. Therefore, for $i,j\in J$,

$$
[s_{\lambda_j}]R_{t,\mu_i}
=T_{ji}-\sum_{a\leq t}L_{ja}U_{ai}
=(S_t)_{ji}.
$$

The Schur complement of $T^{-1}$ at $I$ is $T_t^{-1}$. Since $T^{-1}=Z^{-1}T^{\mathsf T}$, the same Schur complement equals $Z_J^{-1}S_t^{\mathsf T}$. Consequently,

$$
(T_t^{-1})_{\mu_i,\lambda_j}
=\frac{[s_{\lambda_j}]R_{t,\mu_i}}{z_{\mu_i}}.
$$

The centralizer orders are positive, so the established Schur positivity proves

$$
(-1)^{n-\ell(\mu_t)+1}T_t^{-1}\geq0.
$$

Together with Section 4.3, this completes the proof of Theorem 1. ∎

## 7. Explicit inverse factors and determinant consequences

The proof also records explicit formulas for the inverse factors. These are not additional assumptions.

For the lower factor,

$$
(L^{-1})_{ij}
=\langle q_i,s_{\lambda_j}\rangle
=\varepsilon_i\sum_{\nu\in\mathcal A_i}[h_\nu]s_{\lambda_j'}.
$$

The last coefficients are inverse Kostka numbers, computable by Jacobi–Trudi or the signed rim-hook formula of [ER90].

For the upper factor, put $\xi^\nu=\operatorname{Ind}_{S_\nu}^{S_n}1$ and

$$
\eta_j=
\begin{cases}
\xi^{\mu_j},&j\text{ is a root},\\
\xi^{\mu_{p(j)}}-\xi^{\mu_j},&j\text{ is not a root}.
\end{cases}
$$

Then

$$
(U^{-1})_{ij}
=\frac{(-1)^{n-\ell(\mu_i)}}{z_{\mu_i}}\eta_j(\mu_i).
$$

Indeed, $U^{-1}=T^{-1}L=Z^{-1}T^{\mathsf T}L$, so its $(i,j)$ entry is $g_j(\mu_i)/z_{\mu_i}$. The Frobenius characteristic of $\eta_j$ is $\omega g_j$.

The determinant magnitudes are

$$
\left|\det T_{\{1,\ldots,t\},\{1,\ldots,t\}}\right|
=\prod_{i=1}^{t}b_{\mu_i},
$$

and

$$
|\det T_t|=\prod_{i>t}a_{\mu_i}.
$$

For the second identity, use Jacobi's identity and character orthogonality as in Section 4.3. The equality $\prod_{\mu\vdash n}a_\mu=\prod_{\mu\vdash n}b_\mu$ follows here from $|\det T|=\prod_\mu b_\mu$ and $(\det T)^2=\prod_\mu z_\mu$.

At complete-block boundaries, conjugating the remaining character labels gives the usual restriction to partitions with at most $k$ parts. The corresponding classical determinant formula is recorded in [Krattenthaler, Theorem 65].

For the conjugacy-class association scheme, the eigenmatrix is

$$
P_{\lambda\mu}
=\frac{|\mathcal C_\mu|}{\chi^\lambda(1)}\chi^\lambda(\mu).
$$

Thus $P$ differs from $T$ by positive diagonal row and column scalings. Every corresponding trailing inverse has the same entrywise sign as for $T$.

## 8. Examples and computational checks

For $S_4$, the ordering is

| Position | Character partition | Class partition |
| --- | --- | --- |
| 1 | $(4)$ | $(1^4)$ |
| 2 | $(3,1)$ | $(2,1,1)$ |
| 3 | $(2,1,1)$ | $(2,2)$ |
| 4 | $(2,2)$ | $(3,1)$ |
| 5 | $(1^4)$ | $(4)$ |

The inverse signs after the four nonempty deletions are

$$
-,\quad +,\quad -,\quad -.
$$

The only nonroot in its partition forest is position $4$, with parent position $3$.

For $S_7$, the sequence is

$$
-,+,-,-,+,+,+,-,-,-,-,+,+,+.
$$

Exact-arithmetic calculations during the derivation checked:

- every deletion stage for $2\leq n\leq16$, including exact character orthogonality;
- the signed-permutation/Jacobi–Trudi formula for $L^{-1}$ for $2\leq n\leq8$;
- the permutation-character formula for $U^{-1}$ for $1\leq n\leq12$;
- the tableau coefficient identity in Theorem 4 for all shapes, cycle types, and $0\leq d<n$, for $1\leq n\leq7$;
- the forest remainder identity and dominance of children over parents for $2\leq n\leq9$.

The later combinatorial descriptions in Sections 2.2–2.4 were also checked against every recursively generated pair for $1\leq n\leq25$: the row comparison, the diagram bijection and its inverse, and the cyclic colex predecessor all agree exactly.

The first-deletion case also recovers the elementary formula

$$
(T_1^{-1})_{\mu,\lambda}
=\frac{\chi^\lambda(\mu)-\chi^\lambda(1)}{z_\mu}\leq0.
$$

Indeed, $R_{1,\mu}=p_\mu-p_1^n$, since the first dual basis elements are $q_1=s_{(n)}$ and $g_1=e_1^n=p_1^n$.

## References

- **[Knuth05]** Donald E. Knuth, *The Art of Computer Programming*, Volume 4, Fascicle 3: *Generating All Combinations and Partitions*, Addison-Wesley, 2005, §7.2.1.4, Algorithm H, p. 38. The fixed-length colex partition generator; this material was subsequently included in Volume 4A. [Author's book page](https://www-cs-faculty.stanford.edu/~knuth/taocp.html). See also the explicit reference in [Maple].
- **[Maple]** Maplesoft, *Iterator[PartitionFixedSize]*, official documentation. [Online documentation](https://www.maplesoft.com/support/help/Maple/view.aspx?path=Iterator/PartitionFixedSize). Defines colex order by reversing the part lists and cites [Knuth05], Algorithm H.
- **[Peelle14]** Howard A. Peelle, *All integer partitions: J programs compared*, Vector, 2014. [Article](https://vector.org.uk/all-integer-partitions-j-programs-compared/), subsection “Hindenburg”. Gives an implementation of Algorithm H and attributes the construction to C. F. Hindenburg, *Infinitinomii Dignitatum Exponentis Indeterminati* (1779).
- **[Arndt]** Jörg Arndt, *Subset-lex: did we miss an order?*, [arXiv:1405.6503](https://arxiv.org/abs/1405.6503); [author-hosted PDF](https://www.jjj.de/pub/arndt-subset-lex.pdf). Sections 1–2 treat the general order on subsets and its multiset extension. The row-order interpretation here uses that framework after deleting unit parts and reversing the numerical alphabet.
- **[Mac95]** I. G. Macdonald, *Symmetric Functions and Hall Polynomials*, second edition, Oxford University Press, 1995, Chapter I. Standard source for the Hall inner product, the involution $\omega$, Newton identities, Pieri's rule, Kostka numbers, and the Frobenius character formula.
- **[Fayers19]** Matthew Fayers, *A note on Kostka numbers*, 2019. [arXiv:1903.12499](https://arxiv.org/abs/1903.12499). Used for monotonicity of Kostka numbers in the weight under dominance.
- **[ER90]** Ömer Eğecioğlu and Jeffrey B. Remmel, *A combinatorial interpretation of the inverse Kostka matrix*, Linear and Multilinear Algebra **26** (1990), 59–84. [DOI](https://doi.org/10.1080/03081089008817966); [author-hosted PDF](https://sites.cs.ucsb.edu/~omer/DOWNLOADABLE/inversekostka90.pdf). Background for the inverse-Kostka formula in Section 7.
- **[Idei–Oda15]** Hokuto Idei and Fumihito Oda, *The table of marks, the Kostka matrix, and the character table of the symmetric group*, Journal of Algebra **429** (2015), 318–323. [DOI](https://doi.org/10.1016/j.jalgebra.2015.02.001); [related author proceedings note](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1965-01.pdf). Background on the classical permutation-character/Kostka factorization; no assertion is made that it contains the recursive sign theorem proved here.
- **[Krattenthaler]** Christian Krattenthaler, *Advanced Determinant Calculus: A Complement*, Theorems 64–65. [Author-hosted PDF](https://www.mat.univie.ac.at/~kratt/bedlewo/detcomp.pdf). Background on character-table determinants and the restriction to partitions with at most a prescribed number of parts.
