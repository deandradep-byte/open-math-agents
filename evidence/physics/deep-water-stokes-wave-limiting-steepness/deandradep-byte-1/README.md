# Steepness of the extreme periodic Stokes wave in infinite depth

The enclosure for the crest-to-trough height divided by the full wavelength is

$$
0.1410634839792 \ \le H/\lambda \le\ 0.1410634839807 .
$$

Its width is $1.5\cdot10^{-12}$. This is a computer-assisted bound for the limiting wave. The mathematical argument below and the integer calculations in `run.py` are both needed. The proof uses the published uniqueness result of Kobayashi [2]. It does not assume the decimal estimate in the problem.

Run `python3 -I run.py`. Only the Python standard library is needed. The last line is JSON with decimal strings. Two preceding lines give upper bounds for the sampled defect and the integral used in the contraction estimate. The expected integer ceilings in the displayed units are 107816 and 19603.

## 1. Equation and change of variable

Take $t\in(0,\pi)$ to be the surface potential parameter from the crest to the trough, and $T$ the positive inclination in magnitude. Put $S(t)=\int_0^t\sin T(v)\,dv$. The extreme Nekrasov equation [1, Eqs. (1.2)–(1.3), $\nu=0$] is

$$
T(t)=\frac{1}{3\pi}\int_0^\pi
\log\left|\frac{\tan(t/2)+\tan(v/2)}{\tan(t/2)-\tan(v/2)}\right|
\frac{\sin T(v)}{S(v)}\,dv .
$$

Set $x=\log\tan(t/2)$, $p(x)=dt/dx=\operatorname{sech}x$. We write the same letters for functions in this variable and use primes for $x$ derivatives. With $R=(\log S)'$, the system becomes

$$
T=k*R,\quad k(x)=\frac{\log\coth(|x|/2)}{3\pi},\qquad
S(x)=\int_{-\infty}^x p(y)\sin T(y)\,dy,\quad R=\frac{p\sin T}{S}.
$$

We solve for $R$ on the whole line. Neither endpoint of the original parameter interval is removed by a cutoff.

### Two Fourier estimates

Use $\widehat f(\xi)=\int e^{-i\xi x}f(x)\,dx$. Expanding the logarithm gives
$k=(2/(3\pi))\sum_{n\ge1,\ n\ {\rm odd}}e^{-n|x|}/n$. Thus $k$ is positive, belongs to $L^1\cap L^2$, and

$$
m(\xi)=\widehat k(\xi)=\frac4{3\pi}\sum_{n\ge1,\ n\ {\rm odd}}
\frac1{n^2+\xi^2}=\frac{\tanh(\pi\xi/2)}{3\xi},\qquad m(0)=\frac\pi6.
$$

The sum follows by logarithmic differentiation of the Euler product for $\cosh(\pi\xi/2)$. Integrating the square of $\min(\pi/6,1/(3|\xi|))$ with measure $d\xi/(2\pi)$ gives $\|k\|_2^2\le1/9$. For $d\in L^2(\mathbb R)$ and $f=k*d$,

$$
\|f\|_\infty\le\|d\|_2/3,\qquad
(36/\pi^2)\|f\|_2^2+6\|f'\|_2^2\le\|d\|_2^2. \tag{1}
$$

Indeed $(u\coth u)^2\ge1+2u^2/3$. This amounts to $(1-u^2/3)(\sinh u/u)^2\le1$. The coefficients of $u^{2j}$ in $(\sinh u/u)^2$ are $2^{2j+1}/(2j+2)!$, with successive ratios at most $1/3$. Substitute $u=\pi\xi/2$ and apply Plancherel. In particular $f\in H^1$ has a continuous representative vanishing at both ends.

## 2. Explicit reference functions

For $a=i/8$ with $-384\le i\le16$ let $b_a$ be `NUM[i+384]` divided by $10^{36}$. Define

$$
F(u)=\frac{1}{1+e^{2u}},\quad G(u)=\frac13\arctan e^{-u},\quad
L(u)=\frac12\log(1+e^{2u}).
$$

Write $R_0,T_0,E$ for the weighted sums of translates $F(x-a),G(x-a),L(x-a)$ respectively. The following three identities hold exactly.

$$
T_0=k*R_0,\qquad S_0=e^{x-E},\qquad (\log S_0)'=R_0 .
$$

For the first, $F'=-\operatorname{sech}^2/2$ and $G'=-\operatorname{sech}/6$. The transforms of $\operatorname{sech}^2$ and $\operatorname{sech}$ are $\pi\xi/\sinh(\pi\xi/2)$ and $\pi/\cosh(\pi\xi/2)$, respectively, by the beta integral with $v=e^{2x}$. Hence $m\widehat{F'}=\widehat{G'}$. The integration constant vanishes at $+\infty$. The last identity follows from $L'=1-F$ and $\sum b_a=1$. In particular $S_0\sim e^x$ at $-\infty$, $T_0(-\infty)=\pi/6$ and $T_0(+\infty)=0$. The reference function explicitly accounts for the corner.

For reproducibility, the coefficients were found by collocating the defect $D$ below together with $\sum b_a=1$. For each $a<2$ among the shifts the node was
$x=a+1/16-0.7\log(1-e^{-2(2-a)})+0.3e^{1.5(a-2)}$.
Newton iteration started at $b_0=1$ with all other entries zero. After six updates the values were rounded and the coefficient at zero was adjusted to preserve the sum. **No accuracy of this fitting procedure is assumed.** The program verifies the resulting rational vector directly.

### Elementary bounds on the reference functions

`check_weights` verifies $b_0\ge0.6$, $\sum b_a^-\le1/20$ and $\sum b_a^-e^{2a}\le1/10$, where $b_a^-=\max(-b_a,0)$. Thus $\sum|b_a|\le1.1$. For $x\le0$, $R_0\ge0.6/2-0.05=1/4$ and $R_0'\le0.05/2< R_0^2$. For $x\ge0$,

$$
\frac{|F'(x-a)|}{|F'(x)|}
=e^{2a}\frac{(1+e^{-2x})^2}{(1+e^{2a-2x})^2}\le4e^{2a}.
$$

The central coefficient dominates all the negative ones in the derivative, so $R_0'<0$ there and $R_0$ tends to zero from above. Globally,

$$
0<R_0\le1.05,\quad R_0^2-R_0'\ge0,\quad
0<T_0\le1.05\pi/6,\quad S_0'>0.
$$

Set
$$
B=\frac{p}{S_0}=\frac{2e^E}{1+e^{2x}},\quad
D=B\sin T_0-R_0,\quad A=B(\cos T_0+10^{-8}).
$$

## 3. Whole-line validation

The bounds we need, with $\epsilon=10^{-15}$, are

$$
B\le3,\quad S_0(0)\ge1/2,\quad
\int_{\mathbb R}(A^2-16/5)_+\,dx\le9/4,\quad
\|D\|_\infty\le\epsilon,\quad \|D\|_2\le12\epsilon. \tag{2}
$$

**Tails.** For $x\le-96$, put $\delta=e^{x+48}$. All shifts satisfy $e^{x-a}\le\delta$, so
$|1-R_0|\le1.1\delta^2$, $|T_0-\pi/6|\le1.1\delta/3$ and $|E|\le0.55\delta^2$.
Thus $|B-2|\le5\delta^2$ and $|D|\le10\delta$. These inequalities imply $B\le3$ and $A^2<16/5$ there. On the right, `sampled_bounds` verifies $e^{E(0)}\le2$. By monotonicity of $S_0$, $B\le4e^{-x}$ for $x\ge0$. For $x\ge32$ we have $R_0\le1.1e^{4-2x}$ and $T_0\le1.1e^{2-x}/3$. Thus $|D|\le100e^{-2x}$, $B\le3$ and $A^2<16/5$ there. The program checks both tail majorants at their finite endpoints against $\epsilon$, and $e^2<8$.

**Integral over cells.** On the grid $x_j=j/32$ between $-96$ and $32$, use each right endpoint for $E,T_0$ and the left endpoint for the increasing denominator of $B$. In fact $E'\ge-1/20$ and $T_0'\le1/120$ by the negative mass bound. Consequently, for $x_{j-1}\le x\le x_j$ and $h=1/32$,

$$
B(x)\le\frac{2\exp(E(x_j)+h/20)}{1+e^{2x_{j-1}}},\qquad
\cos T_0(x)\le\cos T_0(x_j)+h/120 .
$$

`sampled_bounds` verifies the bound on $B$ and sums the upper bounds on the positive part times the cell length. The sum rounds up to $1.9603$ at four decimal places.

**Between samples of the defect.** All terms of $D$ are analytic on $|\operatorname{Im} z|<\pi/2$, using continuation from the real line. For $z=x+iy$, $|y|\le1$, we have $|1+e^{2z}|\ge\cos(1)(1+e^{2x})\ge(1+e^{2x})/2$. Thus $|R_0(z)|\le2.2$. As $|G'(z)|\le1/3$, $|T_0(z)|\le1.1(\pi/6+1/3)<1$. The difference $\operatorname{Re} L(z)-L(x)$ belongs to $[-(\log 2)/2,0]$. Accounting for the negative coefficients gives $|\exp E(z)|\le2^{1/40}e^{E(x)}$. In particular $|B(z)|\le4B(x)\le12$ and $|D(z)|<100$. Cauchy's inequality on circles of radius one gives $|D^{(64)}(x)|/64!\le100$.

For each grid cell interpolate at the 64 nodes whose offsets from its left endpoint, in units of $h$, are $-31,\dots,32$. We check the extra nodes beyond both ends too. With $v\in[0,1]$ the scaled cell coordinate, the product of distances in grid units is
$P=\prod_{r=0}^{31}(v+r)(1-v+r)\le(32!)^2$.
Thus the interpolation remainder is at most $100(32!/32^{32})^2$.

To control the interpolant itself, use
$P\le (4/3)v(1-v)\,31!\,32!$.
Indeed the product of the correction factors for $r\ge1$ is bounded by
$\exp(\sum_{r\ge1}1/(4r(r+1)))=e^{1/4}<4/3$.
At node $-j$, $0\le j\le31$, the absolute Lagrange basis value is
$P/((v+j)(31-j)!(32+j)!)$. This is at most $4/3$ for $j=0$ and $1/(3j)$ for $j\ge1$, with endpoint values by continuity. The opposite nodes obey the reflected estimate. Summing gives a bound of 6 since $\sum_{j=1}^{31}1/j<5$.

The largest grid bound is at most $107816\cdot10^{-21}$. The program checks six times the actual bound plus the remainder against $\epsilon$. Together with the exponential tails this proves (2), since $128+1/2+1/4<12^2$ after integrating the squared bounds.

## 4. Contraction in an affine $L^2$ space

Let $\rho=1000\epsilon=10^{-12}$ and use the complete metric space

$$
\mathcal C=\{R_0+d:\ d\in L^2(\mathbb R;\mathbb R),\
\|d\|_2\le\rho,\ R_0+d\ge0\ \text{a.e.}\}
$$

with distance $\|R_1-R_2\|_2$. It is nonempty and closed in the affine space. For $R\in\mathcal C$ define $T_R=k*R=T_0+k*d$ and $S_R=\int_{-\infty}^x p\sin T_R$. Positivity of the kernel and (1) give $0<T_R<\pi/2$ at finite $x$, with limits $\pi/6$ and 0. In particular $S_R>0$ and $S_R(x)\sim e^x$ as $x\to-\infty$. Define

$$
u_R=S_R/S_0-1,\qquad
\mathcal F(R)=\frac{p\sin T_R}{S_R}
=R_0+\frac{u_R'}{1+u_R}.
$$

The subscript 0 in $S_0$ denotes the explicit reference function. In general $S_{R_0}\ne S_0$. Direct differentiation gives

$$
u_R'+R_0u_R=D+B(\sin T_R-\sin T_0). \tag{3}
$$

### Uniform bounds on the primitives

For $R_1,R_2\in\mathcal C$ we have

$$
\|u_{R_1}-u_{R_2}\|_\infty\le3\|R_1-R_2\|_2.
$$

In fact (1) bounds the pointwise difference by $t(x)\|R_1-R_2\|_2/(3S_0(x))$. For $x\le0$, $e^E\le B\le3$ gives $t/S_0\le6$. For $x\ge0$, $t/S_0\le2\pi$.

At $R_0$, $u_{R_0}(x)=\int_{-\infty}^x S_0(y)D(y)\,dy/S_0(x)$. Up to zero, $S_0(y)/S_0(x)\le e^{-(x-y)/4}$ for $y\le x\le0$. For $x>0$ keep the contribution through zero bounded by $4\epsilon$, use monotonicity for the next 32 units and integrate the right tail. Hence $\|u_{R_0}\|_\infty\le38\epsilon$ and
$\|u_R\|_\infty\le38\epsilon+3\rho\le\eta=4\rho$.

### Energy estimate

For $w=u_R$ or a difference of two such functions,

$$
\int_l^r(w'+R_0w)^2\,dx
=\int_l^r\big((w')^2+(R_0^2-R_0')w^2\big)\,dx+[R_0w^2]_l^r.
$$

The boundary term vanishes in the whole-line limit since $w(-\infty)=0$, $w$ is bounded and $R_0(+\infty)=0$. Since $R_0^2-R_0'\ge0$, this proves
$\|w'\|_2\le\|w'+R_0w\|_2$ whenever the right side is finite.

Let $d=R_1-R_2$, $f=k*d$ and $w=u_{R_1}-u_{R_2}$. The mean value theorem and $\|T_{R_i}-T_0\|_\infty\le\rho/3$ give $|w'+R_0w|\le A|f|$. Write $X=\|f\|_2$ and $Y=\|f'\|_2$. Integrating the derivative of $f^2$ from each end and averaging gives $\|f\|_\infty^2\le XY$. By (1)–(2),

$$
\|Af\|_2^2\le(16/5)X^2+(9/4)XY
\le q^2\big((36/\pi^2)X^2+6Y^2\big)\le q^2\|d\|_2^2,\qquad q=0.98 .
$$

For the middle inequality `main` checks the discriminant with $\pi$ replaced by $22/7$. Thus $\|w'\|_2\le q\|d\|_2$. At the center (3) gives $\|u_{R_0}'\|_2\le12\epsilon$. Put $V=12\epsilon+q\rho$. We obtain

$$
\|\mathcal F(R)-R_0\|_2\le\frac{V}{1-\eta}\le\rho,\qquad
\operatorname{Lip}(\mathcal F)\le
\frac q{1-\eta}+\frac{3V}{(1-\eta)^2}<1 .
$$

These rational inequalities are checked in `main`. The map is positive, so Banach's theorem applies in $\mathcal C$. At the fixed point $R$, use its continuous representative $\mathcal F(R)$. Then $T=T_R$ solves the limiting equation in section 1 pointwise. Its odd extension has the required crest limits and it is positive and below $\pi/2$ on $(0,\pi)$, with $T(\pi)=0$. By the global uniqueness theorem of Kobayashi [2], this is the angle of the physical extreme periodic wave. No numerical constant from the uniqueness proof is used here.

## 5. From the angle to the height ratio

Along half the free surface let $v$ be the speed in the moving frame and $\ell$ arclength. The absolute potential increment is $C\,dt$ for a constant $C>0$, so $d\ell/dt=C/v$. Bernoulli's law with zero crest speed yields $v^2=2g(y_{\rm crest}-y)$. Moving towards the trough,
$d(v^3)/dt=3gC\sin T$, whence $v^3=3gCS$. Both lengths therefore carry the same constant multiplying $S^{-1/3}dt$. Integrating the vertical component gives $\int_0^\pi S^{-1/3}\sin T\,dt=(3/2)S(\pi)^{2/3}$, and the horizontal component gives a half wavelength. Thus

$$
s=\frac{3S(+\infty)^{2/3}}{4J},\qquad
J=\int_0^\pi S^{-1/3}\cos T\,dt.
$$

Here $+\infty$ in $x$ means $t=\pi$. Use $S_0,T_0$ in the last display to define $s_0,J_0$. The numerator uses the reference endpoint, without assuming that $S_0$ is the integral of $\sin T_0$.

We can evaluate $J_0$ exactly. In the open unit disk let

$$
P(z)=\prod_a\left(e^{-a}+\frac{1+z}{1-z}\right)^{b_a/3}
$$

with the logarithm real on the positive axis. The factors inside parentheses have positive real part. At $z=e^{it}$, $0<t<\pi$, the fraction equals $i\cot(t/2)$. Thus $P(e^{it})=S_0^{-1/3}e^{iT_0}$. The other semicircle is its reflection. Near $1$, factoring out $(1-z)^{-1/3}$ leaves a bounded function, since the coefficient sum is one and the remaining factors have nonzero limits. Hence the radial averages converge by domination by a constant times $|t|^{-1/3}$ on $[-\pi,\pi]$. The mean value property gives $J_0=\pi P(0)$. Since $S_0(+\infty)=\exp(\sum b_a a)$, `approximate_steepness` computes

$$
s_0=\frac3{4\pi}\exp\left(\frac13\sum_a b_a
[2a-\log(1+e^{-a})]\right).
$$

At the fixed point $S/S_0\in[1-\eta,1+\eta]$ everywhere, including the trough by continuity. Also $\cos T_0>1/2$ and $|T-T_0|\le\rho/3$, so $\cos T/\cos T_0\in[1-\rho,1+\rho]$. Apply these bounds to $J$ and the endpoint separately to obtain

$$
s_0\frac{1-\eta}{1+\rho}\le s\le s_0\frac{1+\eta}{1-\rho}.
$$

The final line rounds outwards to multiples of $10^{-13}$.

## 6. Arithmetic audit

* `I` stores integer endpoints divided by $Q=10^{50}$. Floor and ceiling on signed integers round outwards. Division by a positive interval encloses its reciprocal before multiplication. `combine` accounts for the signs of the exact coefficients before summing. All acceptance tests use integers or `Fraction`, and stay active under `python -O`.
* `exp_i` divides by 512, checks magnitude at most $1/2$, encloses the degree 50 Taylor polynomial with an extra unit on either side, then squares nine times. The remainder before squaring is at most $2/(2^{51}51!)$. `sincos` checks magnitude at most one and uses the same degree with error at most $1/51!$.
* `odd_series` computes arctangent or inverse hyperbolic tangent through degree 199 with error at most $4/(3\cdot2^{201})$ on $[-1/2,1/2]$. We use $\pi/4=\arctan(1/2)+\arctan(1/3)$, the tangent subtraction formula, and $\log(1+x)=2\operatorname{atanh}(x/(2+x))$. The program checks that the Taylor remainder budgets are covered by $1/Q$. The exponential arguments in `basis` are nonpositive to avoid cancellation in the range reductions.
* The grid and 401 coefficients serve only to bound explicit functions and constants. The estimates concern the full operator on $\mathbb R$ and do not posit a truncation of the exact solution.

## References

1. C. J. Amick, L. E. Fraenkel and J. F. Toland (1982). [On the Stokes conjecture for the wave of extreme form](https://doi.org/10.1007/BF02392728). *Acta Mathematica* **148**, 193–214. See especially pp. 195–196 for the angle, potential and equation.
2. K. Kobayashi (2010). [On the global uniqueness of Stokes' wave of extreme form](https://doi.org/10.1093/imamat/hxq037). *IMA Journal of Applied Mathematics* **75**, 647–675. Used for global identification of the positive solution.
3. L. E. Fraenkel (2007). [A constructive existence proof for the extreme Stokes wave](https://doi.org/10.1007/s00205-006-0003-y). *Archive for Rational Mechanics and Analysis* **183**, 187–214. Background on the use of a transformed unknown in a contraction argument.
