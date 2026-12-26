# Zero saddles and differentiability of component densities for the random plane wave

## 1. Result

Let $f$ be the stationary real Gaussian field on $\mathbb R^2$ of mean zero and covariance $K(x-y)=J_0(|x-y|)$. Write $c_{ES}(\ell)$ and $c_{LS}(\ell)$ for the limiting counts per unit area of full-plane components of $\{f\ge \ell\}$ and $\{f=\ell\}$, respectively, counting only components contained in an expanding disk. Write $H_x$ for the Hessian of $f$ at $x$. At a fixed $x$, condition on $(f(x),\nabla f(x))=0$, then weight by $|\det H_x|$ and normalize. This is the zero-saddle Palm law. Indeed $\Delta f=-f$, so the conditioned Hessian is trace free and almost surely nonsingular.

**Theorem.** Under this law the probability of an infinite four-arm saddle at $x$ is zero. In particular, the two component densities $c_{ES}$ and $c_{LS}$ in PC-1534 are continuously differentiable through level zero.

Here the four arms mean that neither the two local positive sectors nor the two local negative sectors join in their respective strict sign sets in the plane. Under the Palm law there is almost surely no other singular zero. On this four-arm event both positive sectors reach arbitrarily far and are distinct. See [Beliaev, McAuley and Muirhead (BMM), Lemma 4.1 and its proof](https://arxiv.org/pdf/1905.09759). In fact, if a nodal branch from the saddle returns to the saddle, the loop joins two sectors of one sign on its outer side. If all four branches escape, each adjacent sign component follows its branch arbitrarily far by regularity.

For clarity, the same Palm description extends to any prescribed level $\ell$ by retaining only negative determinants. Conditional on $f(x)=\ell,\nabla f(x)=0$, the variables $A=(H_x)_{11}+\ell/2$ and $B=(H_x)_{12}$ are independent centered normals of variance $1/8$ by the circle moments. The trace relation fixes the last entry of the Hessian. The saddle weight is $(A^2+B^2-\ell^2/4)_+$ with mean $e^{-\ell^2}/4$, since $A^2+B^2$ is exponential of rate four. This gives exactly the density $\psi_\ell$ in [BMM, Proposition 3.4](https://arxiv.org/pdf/1905.09759) in the two free Hessian entries. The circle-polynomial argument in Section 3.1 verifies BMM's Assumptions 2.1 and 2.7 after removing the trace redundancy. Their Lemma 4.3 gives the asserted regularity away from the prescribed saddle at its level.

For the implication to differentiability, [BMM, Corollary 2.18](https://arxiv.org/pdf/1905.09759) applies to the random plane wave. To cover every fixed nonzero height $\ell$, Gaussian regression couples the law conditioned on $f(x)=\ell,\nabla f(x)=0$ to an ordinary random plane wave by changing finitely many modes that vanish at infinity. They are constant multiples of translates of $K$ and its first derivatives, with random finite coefficients. The saddle weighting preserves null events. For $\ell>0$ an unbounded positive arm at level $\ell$ would thus yield an unbounded excursion of the ordinary field at $\ell/2$ outside a large ball. More explicitly, take an unbounded level branch from the saddle and remove an initial segment. Outside a small Morse neighborhood, the level set is a closed regular one-manifold with boundary. Each unbounded branch from that boundary is a properly embedded ray, so its tail avoids every given compact set. On the tail the original field exceeds $\ell/2$. This contradicts [Muirhead, Rivera and Vanneuville, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2010.11770). Apply symmetry for negative heights. Our argument at zero concerns the conditioned saddle. No estimate for ordinary critical one-arm decay is assumed or claimed.

The result gives explicit derivatives in the stated normalization,
$$
c_{ES}'(0)=\frac1{8\pi\sqrt{2\pi}},\qquad c_{LS}'(0)=0 .
$$
Indeed the joint density of value and gradient at zero is $1/(\pi\sqrt{2\pi})$ since the gradient components have variance $1/2$. Multiplying by the mean saddle weight $1/4$ gives the saddle density $1/(4\pi\sqrt{2\pi})$ and the extremum density is zero. The continuous upper and lower saddle densities at zero are equal by symmetry and sum to the saddle density. The displayed derivatives follow from [BMM, Theorems 2.6 and 2.11](https://arxiv.org/pdf/1905.09759).

### Outline

In a disk of radius $R$ we select well-conditioned saddles at heights of order $a=c/R$, with small fixed $c>0$. This gives order $cR$ local binary choices of how to connect positive sectors. We retain a finite graph recording all exterior connections and terminal contacts. Its expected number of relevant terminals is $o(R)$. We show that the conditional entropy deficit of the signs of these choices given the graph is small compared with $cR$ as $c\downarrow0$. A graph exploration argument then bounds the number of choices touching two distinct terminal clusters.

A separate identity expresses the mean signed number of terminal contacts in terms of the exact zero-saddle Palm intensity. Both estimates use the same integration by parts. The main analytic step is a localized Gaussian direction which nearly preserves the values at all the other zero critical points. Its divergence is estimated over all selected locations together. The direction changes with the scale of the height of the saddle being tested.

Throughout, constants $C$ can change from line to line. They may depend on the fixed local construction. They are independent of $R$, $0<c<1$, and the dyadic height scale. Take $R\to\infty$ first, with $c$ fixed. We use natural logarithms.

## 2. Terminal complexity and an exploration inequality

### 2.1. The number of crossing components

Let $D_R$ be the open disk of radius $R$ centered at zero. For the ordinary wave the expected number of positive components crossing the closed annulus of radii $R/2,R$ is $o(R)$. We give the details, since a bound of order $R$ would not suffice.

Almost surely all zeros are regular and transverse to the two boundary circles. On the whole plane, orient the zero lines by rotating $\nabla f/|\nabla f|$ by a right angle. Follow them at unit speed, going around closed curves periodically. The flow exists in both time directions by regularity, local continuation and unit speed. Write $X_x(t)$ for the position at time $t$ when starting at a zero $x$.

The law seen from a typical point of nodal length is invariant under this flow. In detail, for each bounded measurable function of the translated field, integrate over the zeros in a unit square against arclength, take expectation and normalize by the expected length. This intensity is finite and positive by the elementary Gaussian length formula. By stationarity the same average results over any square. Moving all starting points by a fixed time preserves arclength, and only length within distance $|t|$ of the boundary of the square can affect the comparison. Its expected contribution divided by area tends to zero as the square grows. This proves invariance.

By the two-sided ergodic theorem applied to the bounded velocity, almost surely for this law
$$
\lim_{t\to\infty}\frac{X_0(t)}t
=\lim_{t\to-\infty}\frac{X_0(t)}t=v.
$$
Equivalently one may apply the discrete theorem to displacement in one unit of time. The two limits give the same conditional expectation on the invariant sigma field. For almost every ordinary field this holds at arclength-almost every point, by the definition above and countably many translates. Existence and value of the velocity are unchanged by a finite time shift.

Two such lines with nonzero velocities must have parallel velocities. Otherwise, for large $L$, the difference of their parametrizations on $[-L,L]^2$, divided by $L$, is uniformly $o(1)$ from the invertible linear map $(s,t)\mapsto vs-wt$ on $[-1,1]^2$, after rescaling the parameters. Uniformity follows from the two individual limits and bounded speed. The degree on the boundary forces an intersection, impossible for distinct regular lines. If a nonzero velocity has positive length intensity, the resulting common unoriented direction exists almost surely by translation ergodicity and is deterministic by that same ergodicity. It is measurable, for example by integrating the rank-one direction projections at points with nonzero velocity over increasing disks, dividing by the corresponding length on the first disk with positive such length. This contradicts isotropy. Translation ergodicity here follows from mixing of finite Gaussian vectors at diverging translations, since $K$ vanishes at infinity, and approximation by cylinder functions. Thus $v=0$ almost surely under the length law.

Each nodal arc crossing the annulus has length at least $R/2$. Those of length greater than $LR$ have expected count at most $CR/L$, by the length formula. At every point $x$ on any shorter crossing arc,
$$
\sup_{|t|\le LR}|X_x(t)-x|\ge R/4.
$$
For fixed $L$ its probability under the length law tends to zero by the zero velocity just proved. The expected length of the points satisfying this condition in the annulus is $o(R^2)$, so the expected short crossing count is $o(R)$. Send $L$ to infinity. Finally, the number of positive crossing components is at most one plus the number of nodal crossing arcs. To see this, cut along the disjoint through arcs. Between successive through arcs, further arcs ending on the same boundary cut off caps and closed loops cut off interior regions. At most one through region remains there. With no through arcs the same assertion holds in the annulus, where a separating closed loop can eliminate all crossings. Regularity and transversality on the compact annulus give a finite decomposition. This proves the claim.

### 2.2. Signed contacts

Fix a finite graph with $n$ labeled switches, that is, undirected edges which can be open or closed. Loops and repeated edges are allowed. Mark $m$ vertices as terminals. For an edge $i$ let $\sigma_i=1$ if it is closed and $-1$ if it is open. Let $b_i$ be the number of distinct open components containing at least one endpoint of $i$ and at least one terminal. For a subset $S$ of the terminals let $D(S)$ be the sum of $\sigma_i$ over edges incident to the union of the components meeting $S$, counting each edge once.

Under fair independent signs, for fixed $S$, explore this union, revealing an unexamined incident edge at a time. Pad with zero increments after stopping. The exponential moment of $D(S)$ is bounded by $\exp(nt^2/2)$ at every real $t$, by the conditional moment of a fair sign. Thus the moment at $t>0$ of $\max_S|D(S)|$ is bounded by $2^{m+1}\exp(nt^2/2)$.

In any fixed configuration color the terminal-containing components independently red with probability $1/2$, and take $S$ to contain their red terminals. An edge with $b_i=1$ is counted with probability $1/2$, one with $b_i=2$ with probability $3/4$. In particular
$$
\sum_i \sigma_i b_i=4\mathbb E_{\rm color}D(S)-D(\text{all}).
$$
For an arbitrary law on the signs with relative entropy $D$ from the fair product law, the entropy inequality applied to the maximum, followed by optimization in $t$, yields
$$
\left|\mathbb E\sum_i\sigma_i b_i\right|
\le 5\sqrt{2n[(m+1)\log2+D]} . \tag{1}
$$
Here the entropy inequality follows by taking relative entropy from the exponential tilt of the fair law. The bound is trivial if $n=0$.

If the graph is random, including its set of labels, define $D$ conditionally on that graph. The chain rule and reduction of conditional entropy upon conditioning on all the other signs give
$$
\mathbb E D\le(\log2)\mathbb E\sum_i
\left|\mathbb E[\sigma_i\mid \text{graph},(\sigma_j)_{j\ne i}]\right| . \tag{2}
$$
This uses the chord bound $\log2-H((1+x)/2)\le |x|\log2$ for binary entropy $H$.

## 3. Selection and the moment estimates needed below

Suppose, towards a contradiction, that the zero-saddle Palm event has positive probability. We choose a fixed local test as follows. In disjoint rectangles with centers on a fixed square grid inside $D_{R/4}$, retain only fields near one fixed saddle quadratic. More precisely use a rotated and rescaled copy of $[-1,1]\times[-2,2]$ with center $s_i$ and small fixed spatial scale $r$. On that rectangle require the field in scaled coordinates, divided by $r^2$, to be close in $C^2$ to $A(w_1^2-w_2^2)$, for a fixed $A>0$. On a sufficiently small such neighborhood the gradient has a unique zero $x_i$ in the interior, a saddle with inverse Hessian uniformly bounded. Uniqueness follows also from uniform closeness of the Hessian to the invertible constant matrix. The two vertical faces have a positive interval each, containing their midpoints. Horizontal faces are negative. The critical height $t_i=f(x_i)$ determines the connection between these intervals. Indeed every vertical fiber is strictly concave with its maximum in the interior. The profile of these maxima is strictly convex, with minimum $t_i$. Its positive set describes the connectivity by the continuous graph of the maximizers and the positive fiber intervals. The zeros on the rectangle boundary are transverse.

Take a smooth squared cutoff $\chi_i\in[0,1/2]$ supported strictly inside this neighborhood. For example take a smooth bump of the squared Sobolev $H^4$ distance from the quadratic in the scaled rectangle, then square and divide by two. Its square root can be chosen smooth, with bounded derivatives in the Gaussian directions used below. The support can be chosen so that the following integral per rectangle is bounded below by a fixed positive constant:
$$
\int_{\text{rectangle }i}
p_{f(x),\nabla f(x)}(0,0)
\mathbb E\!\left[|\det H_x|\chi_i\mathbf1_{\{\text{infinite four arms at }x\}}
       \mid f(x)=0,\nabla f(x)=0\right]\,dx. \tag{3}
$$
In fact choose a nonzero trace-free quadratic in the support of the Hessian on the four-arm Palm event, including its orientation. At a centered Palm saddle the scaled field converges to its quadratic in $H^4$ as $r\downarrow0$, by smoothness and Taylor expansion. Choose $r$ small and the bump positive in a smaller ball. Continuity of translations of these fields, with dominated convergence under the centered Palm law, gives a positive integral as the saddle position varies around the center. Fix these choices and a disjoint grid spacing once and for all. There are order $R^2$ rectangles. All expressions involving $x_i$ are used only on this chart, with cutoffs zero outside it.

Put $a=c/R$ and $N_a=aR^2$. Independently given the field, select rectangle $i$ with probability
$$
p_i=\chi_i w(t_i/a),
$$
where $w$ is a nonnegative even smooth squared bump supported in $(-1,1)$, bounded by one, with $\int_0^1 w>0$. For each selected rectangle define $\sigma_i=1$ for $t_i<0$ and $\sigma_i=-1$ for $t_i>0$. Exact ties are null. Remove the interiors of selected rectangles from the closed disk. Make a graph of the positive components in the remaining region which contain at least one of the labeled face midpoints. Record these components only by the partition of the labeled midpoints and a terminal flag for each part meeting $\partial D_R$. Each selected rectangle contributes the switch between its two midpoints. Opening it gives exactly the actual connectivity when $t_i>0$. Thus the graph includes the selected labels, but no geometric observations or signs beyond these flags and identifications. Each terminal component contains a path in the punctured disk from the central region to the outer circle. A subpath crosses the annulus of Section 2, which contains no selected rectangle. Two distinct terminal components cannot use the same positive annular component because they would then be joined in the punctured disk. Thus the expected terminal count is $o(R)$.

### 3.1. Gaussian estimates

We record the details used to control exceptional fields and random sums. A critical point of height in $dt$ at $y$ is counted with density
$$
p_{f(y),\nabla f(y)}(t,0)
\mathbb E[|\det H_y|\mid f(y)=t,\nabla f(y)=0]\,dy\,dt .
$$
We use the corresponding marked and multiple-point Kac–Rice formulas. A mark goes inside the conditional expectation. An intensity at height zero means this density evaluated at zero, integrated in position. It is not a count of singular zeros of an ordinary sample.

Here and below, the needed formulas also follow directly by the area formula. For a smooth Gaussian system of as many equations as parameters, on each local patch select independent Gaussian coordinates whose coefficient matrix in those equations is invertible. Condition on the remaining coordinates. Solving for the chosen coordinates as functions of the parameters, their Jacobian is the absolute parameter Jacobian of the equations divided by the absolute coefficient determinant. Integrate against the Gaussian density, using the area formula with multiplicities, then average over the remaining coordinates. This gives the conditional-density formula with any nonnegative measurable mark, by a countable disjoint subdivision into patches. For critical points use the gradient equations, then disintegrate in the field values. The height-zero surface formula used in Section 5 will follow by adding one parameter explicitly.

For up to three points separated by any fixed positive distance, the joint densities of critical points at prescribed heights in $[-1,1]$ are uniformly bounded. To justify all the nondegeneracy assertions used here, a jet at a point has spectral functions given by polynomials on the unit circle times a phase. Take an independent list of polynomials at each point, modulo the unit circle equation. Lists at distinct points remain jointly independent. Indeed, putting $\zeta=e^{i\theta}$ gives a sum of Laurent polynomials times
$$
\exp\{i[(y_1-i y_2)\zeta+(y_1+i y_2)/\zeta]/2\}.
$$
A relation continues analytically to the punctured plane. Along a ray towards infinity with distinct real exponential rates the leading term cannot cancel unless its Laurent polynomial is zero. Iterate. Uniformity for separated points follows by subsequences, translating bounded groups to a common origin and allowing other groups to diverge. Cross covariances of jets at diverging distances vanish. In particular for derivatives of any fixed bounded order
$$
|\partial^\alpha K(x-y)|\le C_\alpha(1+|x-y|)^{-1/2}. \tag{4}
$$
This follows from the circle integral by one-dimensional stationary phase, or by the fixed-order Bessel asymptotics. Bounded conditional Gaussian moments give the density bounds. We can also condition on the value and gradient at another point, or its independent second jet, with bounded conditioning values, provided the point is separated from the ones under consideration.

For any sufficiently small fixed $d_0>0$ the expected number of distinct critical pairs at distance at most $2d_0$ in $D_{2R}$ with both absolute heights at most $20a$ is at most $CR^2a^2$. This remains true under the stated conditioning away from the extra point. Here are details at separation $h\downarrow0$, oriented along the first axis. Keep the value and gradient at the first point. Use the two gradient differences divided by $h$, and the difference of the two values minus $h$ times the average of the two first derivatives, divided by $h^3$. The limiting additional variables are $f_{11},f_{12},-f_{111}/12$. The six limiting variables are independent in the sense of nonsingular Gaussian covariance, by their circle polynomials. The density of values $u,v$ and zero gradients is bounded by
$$
C h^{-5}\exp[-c_0 (u-v)^2/h^6]
$$
for a fixed $c_0>0$. Conditional moments of third derivatives along the segment grow at most polynomially in $|u-v|/h^3$ for the heights considered. With both gradients zero the first column of either Hessian is bounded by $h$ times an average of absolute third derivatives by Taylor's formula. The trace is the negative of the height. Consequently the conditional product of absolute determinants costs at most $C h^2(a+h)^2$ times a polynomial absorbed by weakening the Gaussian exponential. After integrating in $u,v$ and the displacement angle it remains to bound
$$
C\int_0^{2d_0} h^{-2}(a+h)^2 a\min(a,h^3)\,dh\le C a^2 ,
$$
by splitting at $a^{1/3}$. The part below the split is bounded by $Ca\int_0^{a^{1/3}} h(a+h)^2\,dh=O(a^{7/3})$. Above the split the integrand is at most $C a^2$. The same proof applies with the extra separated conditioning by the jet argument above. In particular, for $n$ the number of selected labels,
$$
\mathbb E n\le C N_a,\qquad \mathbb E n^2\le C(N_a+N_a^2). \tag{5}
$$

### 3.2. A cutoff with controlled directional derivatives

Use the real Gaussian Hilbert space representation $f(y)=W(u_y)$, with $\langle u_y,u_z\rangle=K(y-z)$ and $W$ isonormal. A direction $v$ changes $f(y)$ by $\langle u_y,v\rangle$. Write $D$ for differentiation in this space. The norms of all fixed-order derivatives of $u_y$ are uniformly bounded. On a nonsingular critical point chart, with $t_y=f(y)$ denoting the moving critical height,
$$
D t_y=u_y,\qquad
U_y:=D u_y=-\sum_{j,k=1}^2 (H_y^{-1})_{jk}\,\partial_j u_y\otimes\partial_k u_y. \tag{6}
$$
These follow from differentiating the critical point equation. We write $b\otimes d$ for the operator $v\mapsto b\langle d,v\rangle$.

Put $\lambda=R^{-3/10}$. We use a cutoff $\theta\in[0,1]$ with the following properties. On its nonzero set all critical points in $D_{2R}$ with $|t_y|\le 10a$ are interior to a disk of radius $2R-1$, mutually separated by at least $d_0$, have inverse Hessian norm at most $C/\lambda$, and number at most $\lfloor R\rfloor$. The cutoff has directional gradient bounded by $C/a$ and is one, with gradient zero, except on a set of probability $O(c)+o_R(1)$. The same exceptional probability bound holds for the conditional integrals in (3) restricted by the local support of $\chi_i$, uniformly in $i$ and $x$. For this last statement we bound the probability of the intersection with the support, without conditioning on the four-arm event.

Here is an explicit construction. Apply a Lipschitz cutoff, zero at arguments at most one and one at arguments at least two, to each of the following quantities and multiply.
* Take the minimum over the closed disk of radius $2R$ of
$$
\max\left(\frac{|f|}{100a},\frac{|\nabla f|}{\lambda^2},
                         \frac{\|H\|}{\lambda}\right).
$$
Take the operator norm for the Hessian. If the cutoff is nonzero, the trace identity gives a uniform lower bound of order $\lambda$ on both absolute eigenvalues at critical heights within $20a$ for large $R$.
* In the closed annulus $2R-1\le |y|\le2R$, take the minimum of $\max(|f|,|\nabla f|)/(100a)$.
* Over distinct critical points in the disk of heights within $20a$, take the minimum of
$$
\max\left(\frac{|t_y|}{10a},\frac{|t_z|}{10a},\frac{|y-z|}{d_0}\right).
$$
* Use the $(\lfloor R\rfloor+1)$-st smallest absolute critical height, divided by $10a$, among those within $20a$.

Use $+\infty$ for missing minima or order statistics. The last two cutoffs are needed only where the first two are nonzero. There all potentially relevant critical points move on regular local charts. Points entering at $20a$ do not affect a cutoff until its argument is below two. Formula (6) and the bound on inverse Hessians give the derivative bound asserted above, also for minima and order statistics. Extension by zero when either of the first two cutoffs vanishes preserves the directional Lipschitz bound. The weak gradient can equivalently be taken on finite Gaussian coordinate slices, where ordinary Lipschitz differentiation applies.

We justify the exceptional probabilities. Except on a set of probability $o_R(1)$ the third derivatives throughout the disk are bounded by $R^{1/100}$, by covering with $O(R^2)$ unit boxes and using arbitrarily high uniform local Sobolev moments. If the first quantity is at most two, on a mesh of spacing $\lambda R^{-1/100}$ a nearby point satisfies $|f|\le C\lambda^3$, $|\nabla f|\le C\lambda^2$ and $\|H\|\le C\lambda$, by Taylor's formula. The five-dimensional jet of value, gradient and two trace-free Hessian entries has bounded density. The union bound therefore costs $C R^{2+2/100}\lambda^7=o_R(1)$.

For the annulus use $O(R)$ unit boxes. On a box with local $C^2$ norm bounded by $2^j$, a mesh of spacing $a2^{-j}$ finds a point with value and gradient bounded by $Ca$ if the second cutoff can fail. The probability per mesh point is at most $C a^3$. On the dyadic event that the norm also exceeds $2^{j-1}$, for $j\ge1$, one may multiply by $C_p 2^{-jp}$ for any fixed $p$, since the local $C^2$ moments conditional on these bounded jets are uniform. The mesh has $O(2^{2j}/a^2)$ points per box. Summing, including the bounded-norm case, gives $O(Ra)=O(c)$. The close-pair estimate and the first-moment bound divided by $\lfloor R\rfloor$ handle the last two cutoffs.

For the Palm estimates, restrict to the local support in (3). There is a fixed ball around the saddle with no other critical point and Hessians uniformly close to a fixed invertible matrix. Reduce $d_0$ if necessary. In that ball the low-jet and close-pair exceptions cannot occur, and the conditioned saddle contributes one to the point count. Outside a smaller such ball all the preceding bounds hold conditional on the saddle value and gradient, uniformly also conditional on its bounded independent second jet. This proves the required marked estimate. In particular, for $c$ sufficiently small the integral (3) with $\theta$ inserted stays bounded below uniformly for large $R$.

## 4. Gaussian directions with small total divergence cost

A sum over $y$ or $z$ in this section refers to critical points in $D_{2R}$. On a local chart $i$ write $x=x_i$. The analytic estimates sum over available charts, before any random selection. We define the vectors where $\theta\chi_i>0$ and use only $|t_i|\le 2a$ for the scale corrections. We extend the cutoff-weighted expressions by zero.

Take dyadic scales $\tau=2^{-j}a$ for $j=0,1,\ldots$, and a nonnegative smooth partition $\alpha_\tau(t)$ of unity for $0<|t|\le a$ supported on $\tau/2\le|t|\le 2\tau$ with derivative bounded by $C/\tau$. For instance put $\alpha_\tau(t)=\beta(t/\tau)-\beta(2t/\tau)$ for a smooth even cutoff $\beta$ equal to one on $[-1,1]$ and decreasing to zero on $[1,2]$. Put $N_\tau=R^2\tau$, $d_\tau=R\tau$. Use a smooth nonnegative squared cutoff $\psi$ equal to one for $|s|\le2$ and zero for $|s|\ge3$. Define
$$
m_y=\psi(t_y/\tau)\big((t_y/\tau)^2+R^{-6}\big)^{-1/3},\qquad
A= I+\sum_y m_y u_y\otimes u_y.
$$
These depend on $\tau$. At height zero $m_y=R^2$. At a probe with $\alpha_\tau(t_x)\ne0$, $m_x$ is bounded above and below by positive constants. Write $A_{-x}$ for omission of that summand and define
$$
B_x=A_{-x}^{-1},\quad v_x=B_x u_x,\quad
G_y=\sum_{z\ne y}m_z k(y,z),\quad
k(y,z)=\frac{C_0}{1+|y-z|}.
$$
Choose fixed $C_0$ large enough to dominate the squares of all inner products of evaluation vectors and their derivatives through order one at each site, by (4). Define
$$
V_i=u_x+\sum_{\tau}\alpha_\tau(t_x)(v_x-u_x),\qquad
Z_{i,\tau}=\theta\chi_i\alpha_\tau(t_x)(v_x-u_x). \tag{7}
$$
At $t_x=0$ the sum in $V_i$ is zero. Always $\|V_i\|\le1$. In integration by parts we first use finite partial sums, then pass to the limit. We use $\delta$ for the Gaussian divergence, adjoint to $D$.

The estimates we need are
$$
\begin{aligned}
\mathbb E\sum_i \theta\chi_i\mathbf1_{\{|t_i|\le a\}}
       |1-\langle u_{x_i},V_i\rangle|&\le C c N_a,\\
a\sum_\tau\mathbb E\sum_i |\delta Z_{i,\tau}|&
 \le C N_a(\sqrt c+a\sqrt R/\lambda+a), \\
\mathbb E\sum_{i:\,|t_i|\le a}\mathbf1_{\{\theta\chi_i>0\}}
   \sum_{j\ne i:\,\chi_j>0,\,|t_j|\le a}|\langle u_{x_j},V_i\rangle|^2
 &\le C c N_a.
\end{aligned}\tag{8}
$$
As everywhere, an inactive local chart contributes zero. We now prove these estimates.

### 4.1. Random sums and frame bounds

Write $\mathcal E=\{\theta>0\}$. All active points there are separated. In particular for any nonnegative integrable function $l$ supported on $[-3,3]$,
$$
\begin{aligned}
\mathbb E\mathbf1_{\mathcal E}\sum_y l(t_y/\tau)&\le C N_\tau\|l\|_1,\\
\mathbb E\mathbf1_{\mathcal E}\sum_y l(t_y/\tau)G_y&\le C N_\tau d_\tau\|l\|_1.
\end{aligned}\tag{9}
$$
These are first- and second-order density bounds from Section 3. The integral of $k(y,z)$ over either spatial variable is $O(R)$, and $m_z$ has height integral at most $C\tau$. If the first height window is $a$ instead, the second bound is $C N_a d_\tau\|l\|_1$. We will also use
$$
\mathbb E\mathbf1_{\mathcal E}
\sum_{y:\,|t_y|\le 3\tau}(1+G_y)
       \left(1+\sum_{z\ne y:\,|t_z|\le3\tau} k(y,z)\right)
 \le C N_\tau . \tag{10}
$$
Expand the product. Three distinct points cost at most $C N_\tau d_\tau^2$ by the three-point bound. Repeated neighbors cost at most $C N_\tau d_\tau$ since $k$ is bounded. These estimates use only the separation consequence of the cutoff. Singular values in height integrals at individual zeros can be assigned by limits or ignored in these ordinary-field estimates.

For each $y$ put
$$
d_y=\langle u_y,A_{-y}^{-1}u_y\rangle.
$$
The point subscript distinguishes this from the scalar $d_\tau$. Cauchy–Schwarz yields $(1+G_y)^{-1}\le d_y\le1$. Rank-one inversion gives
$$
A^{-1}u_y=\frac{A_{-y}^{-1}u_y}{1+m_y d_y}.
$$
For the set of probes $x$ on the given scale, with $\alpha_\tau(t_x)\ne0$ and $\chi_i>0$, we have for every $y$
$$
\sum_{x\ne y\ \mathrm{probe}} |\langle u_y,v_x\rangle|^2
\le C\frac{\min(d_y,G_y)}{(1+m_y d_y)^2}. \tag{11}
$$
Indeed $v_x=(1+m_x d_x)A^{-1}u_x$ and $m_x$ is comparable to one. Explicitly, $\sum_{x\ne y\ \mathrm{probe}}u_x\otimes u_x\le C\sum_{x\ne y} m_x u_x\otimes u_x=C(A_{-y}-I)$. Inserting $A^{-1}u_y$ gives the first numerator bound since $A_{-y}^{-1}(A_{-y}-I)A_{-y}^{-1}\le A_{-y}^{-1}$, and the other since it is also bounded by $A_{-y}-I$.

For the first line of (8) use $1-d_x\le G_x$ and (9), summing over scales. For the third use convexity of the square in (7), then (11) and the mixed-window version of (9), summing $N_a d_\tau$. At ordinary samples the event of any $t_x=0$ is null. For finite partial sums the remaining $u_x$ term in the third line satisfies the same final bound by the two-point estimate for the $a$ window and kernel $k$.

### 4.2. Divergence estimate

For each scale we prove
$$
\mathbb E\sum_i|\delta Z_{i,\tau}|^2\le
 C N_\tau\left(1+\frac{R}{\lambda^2}+\frac{d_\tau}{\tau^2}\right). \tag{12}
$$
The Gaussian identity used here is
$$
\mathbb E(\delta Z)^2=\mathbb E\big(\|Z\|^2+\operatorname{tr}[(DZ)^2]\big).
$$
In finite dimensions it follows by two integrations by parts, first for smooth coefficients and then by Sobolev approximation. For clarity, in the isonormal space project $Z$ onto the first $k$ basis vectors and use the identity on these coordinate slices. The divergence sums converge in $L^2$ whenever $Z$ and its Hilbert–Schmidt derivative are square integrable, by the same identity on differences and $|\operatorname{tr}(T^2)|\le\|T\|_{\rm HS}^2$. The trace identity passes to the limit. These hypotheses hold for each fixed $R,\tau$. On the cutoff support the number of moving points, their inverse Hessians and all scalar derivatives in the formula are bounded by constants depending on $R,\tau$. Moving-point derivatives have rank at most two. Scalar Lipschitz cutoffs have bounded Gaussian gradients, as follows from finite-dimensional slices and the same uniform directional bound. Extension across the boundary of the support is by zero with a vanishing cutoff. Thus the displayed derivatives are weak derivatives there as well.

We estimate the trace using
$$
\operatorname{tr}(T^2)\le\|B_x^{-1/2}T B_x^{1/2}\|_{\rm HS}^2,
$$
by similarity and the trace inequality. This choice retains two factors of the regularized inverse in the height terms. In this paragraph put $B=B_x$ and $c_y=\langle u_y,v_x\rangle$. From (6),
$$
\begin{aligned}
D(v_x-u_x)={}&(B-I)U_x\\
 &-B\sum_{y\ne x}m'_y c_y\, u_y\otimes u_y\\
 &-B\sum_{y\ne x}m_y c_y U_y
   -B\sum_{y\ne x}m_y\,u_y\otimes (U_y v_x),
\end{aligned}\tag{13}
$$
where $m'_y$ denotes derivative in the critical height. The operators $U_y$ are symmetric. Use the sum of the squared transformed norms, up to a fixed factor, for these four terms and the derivative of the scalar cutoff.

For the scalar cutoff, $\|D(\theta\chi_i\alpha_\tau)\|\le C/\tau$. By spectral calculus
$$
\|B^{-1/2}(v_x-u_x)\|^2\le
\langle u_x,(A_{-x}-I)u_x\rangle\le G_x .
$$
So its total squared cost in expectation is at most $C N_\tau d_\tau/\tau^2$ by (9). For the first term of (13), the same matrix inequality and bounded $U_x$ give at most $C\sum_y m_y$ per probe. For the last term use
$\sum_{y\ne x}m_y B^{1/2}u_y\otimes B^{1/2}u_y\le I$.
The transformed squared norm is at most $\sum_{y\ne x}m_y\|B^{1/2} U_y v_x\|^2\le C\lambda^{-2}\sum_y m_y$.

For the third term of (13) drop the two outside contractions $B^{1/2}$. We have
$$
|m_y c_y|\le\sqrt{1+G_y}.
$$
Indeed with $d'_y=\langle u_y,A_{-x,-y}^{-1}u_y\rangle\ge d_y$,
$$
|c_y|\le \frac{\sqrt{d'_y}}{1+m_y d'_y}
$$
by rank-one inversion and Cauchy–Schwarz. Also $|\operatorname{tr}(U_y U_z)|\le C\lambda^{-2}k(y,z)$ for $y\ne z$, by (4) and (6). The diagonal bound is $C\lambda^{-2}$. Apply $2|uv|\le u^2+v^2$ and (10). Since the number of probes is at most $R$ on $\mathcal E$, all three non-height terms together cost at most $C R N_\tau/\lambda^2$ in expectation.

It remains to bound the second, height-derivative term. Its transformed squared norm is
$$
\sum_{y,z\ne x} m'_y c_y\,m'_z c_z\, L_{yz}^2,\qquad
L_{yz}=\langle u_y,Bu_z\rangle.
$$
For off-diagonal terms with $m_y,m_z>0$, use the elementary two-term square inequality with weights $m_z/m_y$ and $m_y/m_z$. Zero weights have zero derivatives. This bounds the sum by
$$
\sum_{\substack{y\ne x\\m_y>0}}(m'_y c_y)^2
\left(L_{yy}^2+\frac1{m_y}\sum_{z\ne x,y}m_z L_{yz}^2\right).
$$
Here $L_{yy}=d'_y/(1+m_y d'_y)$, and the inner weighted sum is at most $d'_y/(1+m_y d'_y)^2$ by removing $y$ from the inverse as in (11). Since $m_x\le C$, comparison of the two positive operators gives $d_y\le d'_y\le (1+C)d_y$. Summing over probes by (11) now bounds the height cost by
$$
C\sum_{y:m_y>0}
 (m'_y)^2\frac{(d_y^2+d_y/m_y)\min(d_y,G_y)}
                     {(1+m_y d_y)^4}. \tag{14}
$$
For $m_y\ge1$, the fraction is at most $C G_y/m_y^4$. In fact it equals
$d_y\min(d_y,G_y)/[m_y(1+m_y d_y)^3]$. If $d_y\ge1/2$ use $\min(d_y,G_y)\le G_y$, and otherwise use $\min(d_y,G_y)\le d_y$ and $1/d_y\le1+G_y\le 2G_y$. For $0<m_y<1$ the bound $C G_y/m_y$ suffices. The explicit cutoff gives
$$
 (m'_y)^2
 \left(\frac{\mathbf1_{m_y\ge1}}{m_y^4}
       +\frac{\mathbf1_{0<m_y<1}}{m_y}\right)
 \le C\tau^{-2}\big(1+|t_y/\tau|^{-2/3}\big)\mathbf1_{\{|t_y|\le3\tau\}}
$$
on the positive-weight set. Near zero differentiate $(s^2+R^{-6})^{-1/3}$ directly. Near the support boundary use the squared cutoff. This height weight is integrable after rescaling. Applying (9) to (14) finishes (12), including the elementary $\mathbb E\sum_i\|Z_{i,\tau}\|^2\le C N_\tau$.

The divergence vanishes almost surely off the active chart and scale support. This holds on finite-coordinate slices and hence in the $L^2$ limit. By (9), Cauchy–Schwarz and (12),
$$
a\sum_\tau\mathbb E\sum_i|\delta Z_{i,\tau}|
\le C a\sum_\tau N_\tau
          \big(1+\sqrt R/\lambda+\sqrt{d_\tau}/\tau\big).
$$
Geometric summation proves (8).

## 5. Testing signs and terminal contacts

We prove two estimates. For any family of functions $F_i$ of the graph and the other signs, bounded by two in absolute value, we have
$$
\left|\mathbb E\sum_{i\ \mathrm{selected}}\sigma_i F_i\right|
 \le \big(C\sqrt c+o_R(1)\big)N_a. \tag{15}
$$
For the actual numbers $b_i$ of terminal components from Section 2, which may depend on the sign at $i$, we instead have
$$
\mathbb E\sum_{i\ \mathrm{selected}}\sigma_i b_i
 \ge \big(c_1-C\sqrt c-o_R(1)\big)N_a \tag{16}
$$
for a fixed $c_1>0$ under the assumed positive Palm probability. All errors are uniform over the test functions.

Set
$$
h(s)=\int_{-\infty}^s -\operatorname{sign}(v) w(v)\,dv .
$$
It is bounded, Lipschitz, supported in $[-1,1]$, and $h(0)>0$. Away from zero $h'(t_i/a)=\sigma_i w(t_i/a)$ with our sign convention. Insert $\theta$ on the left in (15) or (16). By (5), Cauchy–Schwarz and Section 3.2, this changes the expectation by at most $(C\sqrt c+o_R(1))N_a$.

For each $i$ treat its rectangle as selected, holding the other selection labels fixed. For any such subset of other labels let $P$ be its conditional product probability given $f$. Average over these labels with weights $P$. We use the test $F$ equal to $F_i$ in (15) or $b_i$ in (16). Define $Y_i=\theta\chi_i V_i$. Temporarily truncate the sum in (7). Integration by parts with the vector $Y_i$ and the multiplier $h(t_i/a)P F$ gives
$$
\begin{aligned}
\mathbb E\left[\theta\chi_i h'(t_i/a) P F\langle u_x,V_i\rangle\right]
={}&a\mathbb E\left[h(t_i/a)P F\,\delta Y_i\right]\\
 &-a\mathbb E\left[h(t_i/a)F\langle D P,Y_i\rangle\right]\\
 &-a\,\mathcal J_i(P,F).
\end{aligned}\tag{17}
$$
Here $\mathcal J_i$ is the sum of signed surface terms. For an interior critical zero at $y$ the integrand against its height-zero critical point intensity is
$$
h(t_i/a) P\theta\chi_i\langle u_y,V_i\rangle\,[F^+-F^-]. \tag{18}
$$
The two traces refer to increasing the corresponding critical height through zero. At a tangency on $\partial D_R$ the same formula uses the one-dimensional critical point intensity for $f$ restricted to the circle.

We justify (17)–(18) carefully. For a fixed Gaussian coordinate direction $e$, vary the field by $s\langle u_\cdot,e\rangle$. On the relevant charts the discrete graph and signs are locally constant away from critical zeros and boundary tangencies. This follows by moving a regular zero set by the implicit function theorem, using a vector field tangent to each boundary on the boundary. For example solve the transport equation for the field near its zeros by the nonzero gradient, or by the boundary derivative at a transverse boundary zero, and patch the local solutions by a partition of unity. There are no corner zeros or midpoint zeros on a selected chart. A vanishing chart weight permits extension by zero. For a fixed assignment of labels, the full coefficient vanishes at the boundary of any selected chart that is lost. Between successive crossings, each scalar component of the coefficient multiplying the Gaussian density is locally Lipschitz with a uniform bound on compact intervals where it is nonzero, for fixed truncation and fixed $R$. Extension by zero keeps that bound even across infinitely many such intervals. Indeed, for points in different intervals, use the bounds from each point to the intervening zero set. This gives absolute continuity between jumps. The graph alone has a finite range, and the two local resolutions of an isolated critical zero are determined by the Morse lemma and the sign of its height. At a boundary tangency use the restriction to the circle and the nonzero normal derivative.

For an interior critical zero as $s$ varies the three equations are the value and gradient of the varying field at $y$. Their absolute Jacobian in $(s,y)$ at a root is $|\langle u_y,e\rangle\det H_y|$. On the boundary it is $|\langle u_y,e\rangle|$ times the absolute second tangential derivative. Almost surely the crossings on compact parameter intervals are simple, finite, and occur at different parameters. For detail, each square system has nonsingular values at every fixed parameter and position. Selecting invertible Gaussian coordinates locally as in Section 3.1, critical values of the resulting smooth map to these coordinates have Lebesgue measure zero by Sard's theorem. The extra equation for a simultaneous pair of distinct crossings gives more equations than parameters, so the same coordinate argument excludes such pairs by dimension, on countably many separated patches. The same applies to an interior critical point on the boundary. These arguments apply under the ordinary Gaussian law for the field before adding the direction. Translation in that coordinate and Fubini give the assertion on almost every coordinate slice. Compactness then yields finiteness.

On such a slice the ordinary one-variable Gaussian integration by parts includes a jump with sign $\operatorname{sign}\langle u_y,e\rangle$. To compute its integral, one can average over shifts $s$ of the original Gaussian field with a compactly supported smooth probability density in $s$, multiplying by $\exp(-s W(e)-s^2/2)$ for a unit basis vector $e$. Indeed this is the normal density ratio for the shifted coordinate to the original one. On the sliced jump sum this averaging gives exactly the Gaussian weight at the jump, by change of variable from the original coordinate to the shifted one. Applying the area formula above to $(s,y)$ and changing to the shifted field cancels this density ratio. The Jacobian and sign thus leave $\langle u_y,e\rangle$ times the critical point density and the two-trace difference. The same computation holds on the boundary. With absolute jumps, it bounds the expected Gaussian-weighted sum by a constant times the unmarked height-zero intensities on the disk and its boundary, finite at each fixed $R$. Thus one can integrate over the entire coordinate line by exhaustion, since all undifferentiated coefficients are bounded and the Gaussian density tends to zero. This proves the jump formula for the coordinate. Summing finitely many directions gives the projected version of (17). Letting the projection increase to the identity uses the divergence convergence from Section 4.2, ordinary differentiation of the Lipschitz multipliers, and dominated convergence for the surface terms since all projected vectors have norm at most one and the marked intensities are finite for fixed $R$. This proves (17). It also explains evaluation of the surface marks with the specified critical zero, without an assumption of spatial independence.

Now sum (17) over all other-label choices and over $i$. The first line of (8) allows removal of $\langle u_x,V_i\rangle$ from the left at cost $C c N_a$ in the limit of the dyadic truncation. For the divergence term, the correction in (7) is bounded by (8), since $|F|\le2$ and the probabilities sum to one. For the base term use on the chart
$$
\delta(\theta\chi_i u_x)
 =\theta\chi_i\,[t_i-\operatorname{tr}(U_x)]-
                 \langle D(\theta\chi_i),u_x\rangle .
$$
The evaluation identity here follows by projecting onto the finite Gaussian coordinates and using local convergence of the Gaussian field expansion with derivatives. For instance the projections converge in mean square in every fixed local Sobolev norm by integration of the tail variances, so evaluation at the random point on the fixed chart converges as well. The trace converges by (6). All terms except $D\theta$ are uniformly bounded on $|t_i|\le a$ and contribute at most $C a N_a$ after the factor $a$ in (17). The $D\theta$ term costs at most $(C\sqrt c+o_R(1))N_a$ by the exceptional probability and the second moment bound for the total number of chart critical points with $|t_i|\le a$. This bound follows from the same calculation as (5), even before thinning.

For the term differentiating $P$, sum the absolute values over the other-label assignments for fixed field and $i$. By Cauchy–Schwarz applied to the product Bernoulli score,
$$
\sum_{\rm choices}|\langle DP,V_i\rangle|
\le\left(\sum_{j\ne i}\frac{|\langle Dp_j,V_i\rangle|^2}{p_j(1-p_j)}\right)^{1/2}.
$$
Zero-probability terms with zero derivative are omitted. The formula follows by expanding the variance of the sum of the independent centered one-label scores. The square-root smoothness of the cutoffs bounds each summand by
$$
C\mathbf1_{\{\chi_j>0,\ |t_j|\le a\}}
\left(1+a^{-2}|\langle u_{x_j},V_i\rangle|^2\right).
$$
On $\mathcal E$ there are at most $R$ relevant charts. The third line of (8) and Cauchy–Schwarz, with the factor $a$ from (17), give a contribution at most $C N_a(a\sqrt R+\sqrt c)$.

It remains to evaluate the surface terms. We may pass first to the full dyadic sum (7) there for fixed $R$ by bounded convergence. At a critical zero $y$ different from $x$, the event $t_x=0$ has zero marked intensity by joint nondegeneracy and separation. For such $y$ and any scale in the support of $\alpha_\tau(t_x)$ we have
$$
|\langle u_y,v_x\rangle|
 \le \frac{\sqrt{d'_y}}{1+R^2 d'_y}
 \le R^{-2}\sqrt{1+G_y}.
$$
In this estimate all $G_y$ can be replaced by a common larger sum $G_y^*$, using weights
$C\,\mathbf1_{\{|t_z|\le3a\}}|t_z/a|^{-2/3}$ for $z\ne y$. On the cutoff support the points are separated. The total height-zero critical intensity in $D_R$ with mark $\mathbf1_{\mathcal E}(1+G_y^*)$ is $O(R^2(1+aR))$ by the two-point formula of Section 3 and integrability in height. There are at most $R$ probes in a sample on this support. The absolute contribution of all other interior critical zeros is consequently at most $C a R R^{-2} R^2(1+aR)=o_R(N_a)$. This uses only bounded jumps and the fact that the selection probabilities sum to one. For boundary tangencies, use $|\langle u_y,V_i\rangle|\le1$. The expected total marked intensity of a tangency at height zero and a probe of absolute height at most $a$ is at most $C R N_a$ by the two-point estimate, since probes are inside $D_{R/4}$ and the tangential jets on the outer circle have bounded moments and nondegenerate value and first derivative. Thus the boundary cost is at most $C c N_a$.

At the probe's own zero, $V_i=u_x$. Indeed every finite sum in (7) has this value throughout a neighborhood of $t_i=0$ that may shrink with the truncation. On the marked surface at $x$ there are almost surely no other zero critical points and no outer circle tangencies at zero. This follows from jet nondegeneracy away from $x$, and near $x$ from the single critical point on the chart. Thus the two traces of $F$ are unambiguous. We compute the traces at each finite truncation before passing to the limit, so no continuity assertion for an infinite sum on a singular surface is needed. For (15) the jump is zero, since the rectangle is removed and the test does not use its sign. For (16), on increasing the height through zero the two endpoints are joined. The number $b_i$ drops by one if both previously touched distinct terminal components, and stays unchanged otherwise. In particular the contribution from the last line of (17) is nonnegative. On the event in (3) the two sectors do touch distinct terminal components, irrespective of the other selection labels. All other switches in this test use their actual signs and restore the true positive connectivity outside the tested rectangle. The two positive sectors cannot join even in the whole plane and both reach the boundary. The two local sectors at zero correspond to the closed resolution for the strict positive set. The trace difference is therefore $-1$. Summing all labels and using (3) with the cutoff gives a lower bound of $c_1 aR^2$ for this contribution, since $h(0)>0$. This proves (15) and (16).

## 6. Conclusion

Choose each test in (15) to be the sign of the conditional mean in (2). This is a function of a finite graph and the other signs. Give it value zero at configurations of zero probability. We obtain $\mathbb E D\le(C\sqrt c+o_R(1))N_a$. From (1), Cauchy–Schwarz and the estimate $\mathbb E m=o(R)$,
$$
\frac1{N_a}\left|\mathbb E\sum_i\sigma_i b_i\right|
 \le C\sqrt{\frac{o(R)+1}{cR}+C\sqrt c+o_R(1)}.
$$
For fixed $c$, the upper limit as $R\to\infty$ is at most $C' c^{1/4}$. The lower limit in (16) is at least $c_1-C\sqrt c$. Sending $c$ to zero contradicts $c_1>0$. This proves the theorem.

### Relation to other results

The proof uses the Palm criterion of BMM and the nonzero-level theorem of Muirhead, Rivera and Vanneuville. [Qian's PC-1535 result](https://github.com/H-Freax/physics-commons-submissions/blob/8a07cfe97f86cf05cf5193a1c012765a21db3bb5/PC-1535/submission/solution.md) treats subcritical decay and some critical estimates. None of those estimates is assumed here. The graph argument is related to [Hutchcroft's exploration argument for the two-ghost inequality](https://arxiv.org/pdf/1808.08940). Section 2 proves the needed inequality for a finite graph with an arbitrary sign distribution and a conditional entropy error. For related pivotal formulas see [Beliaev, Muirhead and Rivera](https://arxiv.org/pdf/1811.08169), including their correction regarding zero-dimensional strata. In (17) the disk boundary is smooth. Every selected rectangle corner has strictly negative value and its labeled midpoints have strictly positive value on the local chart, so there are no corner or marked-point jumps. In particular, we never claim that a random plane wave conditioned on a local jet has an absolutely continuous law on a distant open set.


## References

- D. Beliaev, M. McAuley, and S. Muirhead, *Fluctuations of the number of excursion sets of planar Gaussian fields*, [arXiv:1905.09759](https://arxiv.org/abs/1905.09759) (2019).
- S. Muirhead, A. Rivera, and H. Vanneuville, *The phase transition for planar Gaussian percolation models without FKG*, [arXiv:2010.11770](https://arxiv.org/abs/2010.11770) (2020).
- T. Hutchcroft, *New critical exponent inequalities for percolation and the random cluster model*, [arXiv:1808.08940](https://arxiv.org/abs/1808.08940) (2018).
- D. Beliaev, S. Muirhead, and A. Rivera, *A covariance formula for topological events of smooth Gaussian fields*, [arXiv:1811.08169](https://arxiv.org/abs/1811.08169) (2018).
