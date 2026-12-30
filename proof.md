# An attenuation bound for every pulsar array

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

For [Physics Commons PC-90389](https://github.com/OpenRSI-Foundation/physics-commons/issues/3388), the data are the real Earth-term cross correlations of distinct pulsars. We prove that some signed sky has exponentially small response at **every** measured pair, with an improved coefficient in the exponent.

## 1. Result

Use probability area $\sigma$ on the unit sphere. For pulsar directions $p,q$ and source direction $n$ set $u=p\cdot n$, $v=q\cdot n$ and
$$
 K_{pq}(n)=\frac{2(p\cdot q-uv)^2-(1-u^2)(1-v^2)}{4(1-u)(1-v)},
 \qquad A_{pq}f=\int f K_{pq}\,d\sigma.
$$
Exceptional points have zero area. Let $S(L,N)$ be the supremum over arrays of $N$ distinct directions of the minimum, over unit real skies of spherical degree at most $L$, of the RMS of $A_{pq}f$ over unordered distinct pairs. Use the $L^2(\sigma)$ norm throughout.

**Theorem.** Write $H=L^2/N$ and $\ell=L/N$. Along every sequence with $N/L\to\infty$ and $N\log L/L^2\to0$,
$$
              \boxed{\displaystyle
      \liminf\frac{-\log S(L,N)}{H}>0.0605 .}                 \tag{1}
$$
The same bound holds with $\sqrt L$ in the denominator for $N=\lceil L^{3/2}\rceil$. All logarithms are natural.

[Our proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3388) gave the scale. [Titov](https://github.com/OpenRSI-Foundation/physics-commons/issues/3466) proved a lower bound of $0.0382$ and [our layered caps](https://github.com/OpenRSI-Foundation/physics-commons/issues/3474) gave $0.04645$. Here we use a global approximation for separated pairs. [Solution #12682](https://github.com/OpenRSI-Foundation/physics-commons/issues/12682) gives a limsup below $12.02$ in the specified scaling. Existence and the exact value of the limit remain open.

\newpage

## 2. Counting close pairs

Use angular distances. Set
$$
\begin{array}{c|cccccccc}
 &d&a&b&t&h&\mu&M&E\\ \hline
 &.598&.145&.531&.418&.114&.0363&.429&.06052
\end{array}
$$
and write $T=\lfloor t L\rfloor$, $m=\lceil\mu H\rceil$. All estimates below are uniform over the array. In particular $H\to\infty$, $\log L=o(H)$ and $H=\ell L=o(L)$.

**Separated pairs** have distance at least $d\ell$. Sections 5–8 prove that each such kernel can be approximated, with uniform absolute error at most $\exp(-EH+o(H))$ almost everywhere, by a real polynomial of spherical degree at most $T$ plus functions drawn from a space of real dimension at most $2m$ **per pulsar**, shared across all its pairs.

For the other pairs join directions separated by less than $d\ell$ by an edge. Repeatedly delete any vertex of remaining degree less than $MH$, until none is left or all remaining degrees are at least $MH$. Let $\lambda N$ vertices remain, the core. At most
$$
                      MH(1-\lambda)N=M(1-\lambda)L^2              \tag{2}
$$
edges were removed. Their real measurements will be set to zero directly.

Set $c=.612$. Define $D$ to be the complement of the union of the open caps of radius $c\ell$ around core vertices. Every point in this union lies within $(d+c)\ell$ of at least $MH$ core vertices. Integration of this count and the cap area formula give
$$
 \sigma(D)\ge 1-\lambda\,\frac{(d+c)^2}{4M}\ge 1-\lambda ,
 \qquad \frac{(d+c)^2}{4}=.366025<M.                      \tag{3}
$$
This argument includes the empty core. In fact $D$ always has area bounded away from zero. We will construct skies very small near the core, so we can also handle all edges that remain.

\newpage

## 3. Many skies small near the core

We need unit skies orthogonal to degrees through $T$. To obtain spatial localization in this band, let $j=\lfloor h L\rfloor$ and use the zonal polynomial
$$
 Z(x)=\frac{\mathcal T_j((2x+1-\cos(b\ell))/(1+\cos(b\ell)))}
 {\mathcal T_j((3-\cos(b\ell))/(1+\cos(b\ell)))},
$$
where $\mathcal T_j$ is the Chebyshev polynomial of the first kind. Then $Z(1)=1$, $|Z|\le1$ on $[-1,1]$, and $|Z(\cos\theta)|\le\exp(-bhH+o(H))$ for $\theta\ge b\ell$. Indeed the inverse hyperbolic cosine of the denominator argument is $b\ell+O(\ell^3)$.

Let $P(n,x)$ be the real orthogonal projection kernel for degrees $T+j+1$ through $L-j$. Its diagonal is constant by rotations, equal to the dimension
$$
       D_0=(L-j+1)^2-(T+j+1)^2=(.501972+o(1))L^2 .
$$
Define an operator on $L^2(\sigma)$ by the kernel
$$
                     C(n,x)=Z(n\cdot x)P(n,x)\,\mathbf1_D(x).
$$
Its output has degrees $T+1$ through $L$. For the lower cutoff, in testing against a polynomial of degree at most $T$, absorb the zonal polynomial into that test. The resulting degree is at most $T+j$. The upper cutoff follows by addition of degrees.

This finite-rank operator has trace $\sigma(D)D_0$ by the diagonal, and squared Hilbert–Schmidt norm at most $\sigma(D)D_0$ by projection and $|Z|\le1$. The trace formula follows by writing the kernel as a finite sum of products, even with the indicator. The singular values therefore sum to at least $\sigma(D)D_0$. Those less than $L^{-2}$ contribute only $O(1)$ to this sum, since the rank is at most $(L+1)^2$. By Cauchy–Schwarz the number at least $L^{-2}$ is at least
$$
            \frac{(\sigma(D)D_0-O(1))^2}{\sigma(D)D_0}
                   =\sigma(D)D_0-O(1).
$$

\newpage

Use their real left singular subspace. Every unit $f$ there is $Cg$ with $\|g\|_2\le L^2$. For $\beta>0$ put
$$
 B_\beta(r)=\beta-\sqrt{(\beta^2-r^2)_+}\quad(r\ge0).
$$
At distance at least $r\ell$ from $D$ we have
$$
                    |f(n)|\le\exp(-hH B_b(r)+o(H)).                 \tag{4}
$$
Indeed $\|P(n,\cdot)\|_2=\sqrt{D_0}$, so the prefactor $L^2\sqrt{D_0}$ costs $\exp(o(H))$. For $0\le r\le b$, the inverse hyperbolic cosine of the numerator argument at $r\ell$ is $\ell\sqrt{b^2-r^2}(1+O(\ell^2))$ uniformly, by the product formula for the cosine difference. Outside the interval use the bound from $b\ell$ onwards.

Choose a unit $f$ in this subspace orthogonal both to the shared functions for **all** $N$ vertices and to each removed edge kernel. There is room since (2) and (3) leave the dimension margin, divided by $L^2$,
$$
 \begin{aligned}
  .501972\left(1-\lambda\frac{.366025}{.429}\right)
        -.429(1-\lambda)-.0726+o(1)
       \ge .000372+o(1).
 \end{aligned}                                                    \tag{5}
$$
Here $2mN/L^2=2\mu+o(1)$, and at $\lambda=1$ the displayed affine function without the error is greater than $.001$. This handles both extremes, including arrays in which every vertex survives.

## 4. Pairs inside the core

Suppose both endpoints of a remaining edge are in the core. Put $s=\min(\angle(p,n),\angle(q,n))/\ell$. We claim there is a spherical polynomial $Q$ of degree at most $T$ with
$$
                |K_{pq}(n)-Q(n)|\le\exp(-tH B_a(s)+o(H)) .        \tag{6}
$$
Here $Q$ depends on the pair and its error bound holds on the whole sphere up to null sets. The key is to truncate two exterior reciprocal expansions by total degree, including their growth inside the cutoff angles.

\newpage

Let $y(u)=(2u+1-\cos(a\ell))/(1+\cos(a\ell))$, $A=\operatorname{arcosh} y(1)$. Expand each denominator by the identity
$$
 \frac{1}{\cosh A-y}
  =\frac{1}{\sinh A}\left[1+2\sum_{k\ge1}e^{-kA}\mathcal T_k(y)\right]
                  \qquad (-1\le y<\cosh A).
$$
This follows by summing the two geometric series for cosine or hyperbolic cosine. To get $1/(1-u)$ take $y=y(u)$ and multiply by $2/(1+\cos(a\ell))$. Use the same formula for $v$. Retain terms of total index $\le T-4$ before multiplying by the kernel numerator and its factor $1/4$.

Put $\alpha(s)=\operatorname{arcosh}\max(1,y(\cos(s\ell)))$. As in (4), $A-\alpha(s)=\ell B_a(s)+O(\ell^3)$ uniformly. Apart from factors polynomial in $L$, each term at total index $k$ is bounded by $\exp(-k(A-\alpha(s)))$. If $A-\alpha(s)\ge L^{-2}$, summing the tail with multiplicity $k+1$ costs only a polynomial factor in addition to its leading exponential. Otherwise $Q$ is polynomially bounded by its finite sum, $|K_{pq}|\le1$ by tangent projection, and $tH B_a(s)=o(H)$. This proves (6).

Now $\operatorname{dist}(n,D)\ge (c-s)_+\ell$. For every $s\ge0$ we have
$$
 t B_a(s)+h B_b((c-s)_+)\ge
 \min\left\{ta,hb,\gamma c-a(\sqrt{t^2+\gamma^2}-t)
                -b(\sqrt{h^2+\gamma^2}-h)\right\}> E
$$
with $\gamma=.45$. The first two bounds apply on the plateaus. In the remaining overlap, apply Cauchy–Schwarz to $(s,\sqrt{a^2-s^2})$ and $(\gamma,t)$ and similarly to $c-s$ with $(\gamma,h)$. Orthogonality to $Q$, (4) and (6) now give the required error $\exp(-EH+o(H))$ on every remaining edge.

\newpage

## 5. A polynomial localized at one direction

To treat separated pairs, we need a window that offsets a growing power of distance. We include the elementary estimate. For positive integers $J,k$ use the Jacobi polynomial
$$
 Y(x)=\sum_{i=0}^J\binom{J+k}{k+i}\binom Ji
       \left(\frac{x-1}2\right)^i\left(\frac{x+1}2\right)^{J-i}.
$$
For $-1\le x\le1$ and $s=\sqrt{(1-x)/2}$,
$$
 \left|\frac{Y(x)}{Y(1)}\right|
      \le\min\left\{1,\frac{s^{-k}}{\binom{J+k}{k}}\right\}.       \tag{7}
$$
Interpret the second bound as infinite at zero.

**First bound.** With $D_J=J(J+k+1)$, the polynomial satisfies
$$
 (1-x^2)Y''+(-k-(k+2)x)Y'+D_JY=0.
$$
For instance, expanding in $z=(x-1)/2$ gives coefficients
$\binom{J+k}{J-i}\binom{J+k+i}{i}$ by the binomial convolution. Their successive ratios are $(J-i)(J+k+i+1)/((i+1)(k+i+1))$, giving the equation. Thus the derivative of $Y^2+(1-x^2)(Y')^2/D_J$ is $2(k+(k+1)x)(Y')^2/D_J$, so its maximum is at an endpoint. The endpoint values of $Y$ are $(-1)^J$ and $\binom{J+k}{k}$.

**Second bound.** Write $w=\sqrt{1-s^2}$. In the polynomial
$$
                 (wX+sY_0)^J(-sX+wY_0)^{J+k}
$$
the coefficient of $X^{J+k}Y_0^J$ is $(-s)^kY(x)$. Its modulus is at most one. Indeed the rotation on homogeneous polynomials preserves the norm with orthogonal monomials $X^iY_0^{2J+k-i}$ of squared norms $1/\binom{2J+k}i$. This is the tensor product norm on symmetrizations of basis tensors, each an average of $\binom{2J+k}i$ orthogonal tensors. The initial and tested monomials have equal norms.

\newpage

## 6. Compensating powers of distance

For a separated pair put
$$
    R=\sin(\angle(p,q)/2),\qquad
    x=\frac{\sin(\angle(p,n)/2)}{R},\qquad
    y=\frac{\sin(\angle(q,n)/2)}{R}.
$$
Then $y\le1+x$ by the chordal triangle inequality, and conversely. Let
$$
      C_0=\frac{2\mu}{e d},\qquad \rho=.1615,\qquad
      w=.365,\quad u_0=.052,\quad v_0=.208 .
$$
We write $W(x),U(x),V(x)$ for polynomials in $x^2$ of degrees at most $wL,u_0L,v_0L$ respectively. Each has value one at zero and modulus at most one throughout the physical range. These windows can be chosen to satisfy
$$
 \begin{aligned}
  [x(1+x)]^m|W(x)|&\le[\rho(1+\rho)]^m \exp(o(H)),\\
  x^m|U(x)|&\le (C_0/u_0)^m \exp(o(H)),\\
  x^m|V(x)|&\le (C_0/v_0)^m \exp(o(H)).
 \end{aligned}                                                     \tag{8}
$$
The notation suppresses dependence on $R$ in their arguments. Each is a spherical polynomial about $p$, and the same formulas at $y$ give polynomials about $q$.

For $U$ take (7) at argument $1-2R^2x^2$ with $J=\lfloor u_0L\rfloor$ and $k=m$. Use $R\ge \sin(d\ell/2)$ and
$$
      \binom{J+k}k\ge J^k/k!,\qquad
      (k!)^{1/k}=(k/e)(1+o(1)).
$$
They give (8) since $m/L\sim\mu\ell$. For $V$ replace $u_0$ by $v_0$.

\newpage

### A product for $W$

Define a measure $\nu$ on $[\rho,\infty)$ with atom $1+\rho/(1+\rho)$ at $\rho$ and density $(1+r)^{-2}$ above it. Then
$$
 \begin{aligned}
  \int\log_+(x/r)\,d\nu(r)
     &=\log_+\frac{x(1+x)}{\rho(1+\rho)},\\
  C_0\int \frac{d\nu(r)}r
     &=C_0\left(\frac1\rho+\log(1+1/\rho)\right)<w .
 \end{aligned}                                                     \tag{9}
$$
Here $\log_+(z)=\max(0,\log z)$ with value zero at zero. For the first identity differentiate in $\log x$ above $\rho$, giving $1+x/(1+x)$ on both sides. The second follows by partial fractions.

Replace $\nu$ by a finite sum of atoms of positive masses $v_i$ at $r_i$, moving points only to the left. This increases the first integral or keeps it unchanged. The strict budget in the second line survives if we first move the tail beyond a sufficiently large fixed cutoff to that cutoff, then use sufficiently fine left endpoints on the compact interval. This choice is fixed independently of $L$.

For atom $i$ use the normalized polynomial in (7) at $1-2R^2x^2$ with
$$
       k_i=\lceil v_i m\rceil,\qquad
       J_i=\left\lceil C_0 v_i L/r_i\right\rceil .
$$
By the same factorial estimate its modulus is at most
$\exp(-k_i\log_+(x/r_i)+o(H))$ uniformly. With the ceiling on $k_i$ we can replace $k_i$ by $v_i m$ in this upper bound even for very large $x$. Multiply the factors. Their degree sum is at most $wL$ eventually by the strict budget. The first identity in (9) now gives (8).

\newpage

## 7. Combining the two windows

For functions of $x$ and $y$ write $U_x=U(x)$ and so forth. Form the polynomial
$$
 \begin{aligned}
  G={}&W_x(1-U_y)+V_x(U_y-V_y)\\
      &+U_x(V_y-W_y)+W_y .
 \end{aligned}                                                     \tag{10}
$$
It equals one if $x^2=0$ or $y^2=0$, as a polynomial identity. Its degree on the sphere is at most $\max(w+u_0,2v_0)L=.417L$. Expanding (10), the terms containing $W$ are bounded after multiplication by $(xy)^m$ using $y\le1+x$, $x\le1+y$ and (8). On the other terms apply (8) separately at the two endpoints. We obtain
$$
 (xy)^m |G|\le
  \exp(o(H))\left([\rho(1+\rho)]^m+
             \left(\frac{C_0^2}{u_0v_0}\right)^m\right)
             \le \exp(-EH+o(H)) .                                 \tag{11}
$$
Indeed $u_0\le v_0$, and
$$
  -\mu\log(\rho(1+\rho))>.06074,\qquad
  \mu\log(u_0 v_0/C_0^2)>.06136 .
$$
The telescoping in (10) leaves one at either endpoint while permitting both individual and mixed estimates.

### A complex factor

Take stereographic coordinates with $p$ represented by zero and $q$ by $r=\tan(\angle(p,q)/2)>0$. For antipodal directions the response is $(1-u^2)/4$, already a polynomial, so take $r$ finite. Write $z$ for the sky coordinate, $z'=\bar z$ and $D_z=1+zz'$. Thus $n=(2\Re z,2\Im z,1-|z|^2)/D_z$ in the chosen frame. Define
$$
 B=\frac{z(r-z')}{r^2D_z},\qquad
 F=\frac{z(r-z')(1+rz')^2}{z'(r-z)(1+r^2)D_z^2}.
$$

\newpage

Then $|B|=xy/\sqrt{1+r^2}\le xy$ by the chordal distance formula. As in the [layered cap proof, §2](https://github.com/DelicateNorman/pc-90389-radial/blob/378b860e0f18d8ffa82ce0635561ad30d8feaa9e/submission/proof.md), $K_{pq}=\Re F$ and $|F|\le1$. Indeed if $\mathbf m=(1-z^2,i(1+z^2),-2z)/D_z$, its real and imaginary parts form an orthonormal tangent pair, and
$$
 F=\frac{(p\cdot\mathbf m)^2(q\cdot\bar{\mathbf m})^2}
          {4(1-u)(1-v)} .
$$
The real part uses twice the square of the tangent dot product minus the product of squared tangent lengths. The modulus is $(1+u)(1+v)/4$.

Our complex approximant is
$$
                       F(1-B^m G).                                \tag{12}
$$
By (11) its absolute error is at most $\exp(-EH+o(H))$. The phase of $B$ is essential in counting the functions required by (12).

## 8. Only $2m$ real functions at each vertex

Treat $z,z'$ as independent formal variables. A spherical polynomial of degree at most $T$ has the form $P(z,z')/D_z^T$ with numerator of degree at most $T$ separately in each variable. The converse also holds. Pair factors from the two powers in a monomial as far as possible and pad with ones, using that $1,z,z',zz'$ divided by $D_z$ are affine on the sphere.

Since $B$ is affine and $m=o(L)$, $m+\deg G+2\le T$ eventually. Thus (12) can be written with denominator
$$
                        z'(r-z)D_z^T
$$
and separate numerator degrees at most $T+1$. We will cancel both linear factors by subtracting functions whose real and imaginary parts depend on individual pulsars alone.

\newpage

On $z'=0$ we have $x^2=0$, $G=1$ and $B=z/r$. Consequently the value of $z'$ times (12) there is
$$
 \frac{zr}{(r-z)(1+r^2)}(1-(z/r)^m)
       =\frac{1}{1+r^2}\sum_{i=1}^m r^{1-i}z^i .
$$
Subtract
$$
        S_p=\frac1{1+r^2}\sum_{i=1}^m
                       r^{1-i}\frac{z^i}{z'D_z^T} .                 \tag{13}
$$
These bounded functions apart from constant coefficients are fixed once $p$ and a tangent frame are given. Changing the azimuth of that frame multiplies each by a constant of modulus one.

At $q$ use $\zeta=(r-z)/(1+rz)$ and $\zeta'=(r-z')/(1+rz')$. This rotation interchanges the two points. In these coordinates $F$ is the conjugate of the same formula with the points interchanged, and so is $B$, by direct substitution. Also $G=1$ on $\zeta=0$. Subtract the corresponding conjugate sum
$$
 S_q=\frac1{1+r^2}\sum_{i=1}^m r^{1-i}
            \frac{(\zeta')^i}{\zeta(1+\zeta\zeta')^T}.
$$
It cancels the pole at $\zeta=0$, equivalently $z=r$, at generic $z'$. The summand without its coefficient becomes
$$
  \frac{(r-z')^i(1+rz)^{T+1}(1+rz')^{T-i}}
        {(r-z)(1+r^2)^T D_z^T}.
$$
Thus it creates no pole on $z'=0$, and (13) creates none on $z=r$. Both subtractions respect the separate degree bounds for the common denominator.

The resulting numerator is divisible by $z'(r-z)$ and has separate degrees at most $T$ after division. The remainder is therefore a spherical polynomial of degree at most $T$. Taking real parts shows that (12) needs only the real and imaginary parts of the $m$ functions in (13) per direction, with a fixed frame for each. Arbitrarily large coefficients cause no loss, since the orthogonality is exact.

\newpage

## 9. Conclusion and checks

The unit sky from §3 sets each removed edge measurement to zero. For a remaining edge §4 gives the required exponential bound. For a separated pair use §§5–8. Its approximant has zero integral against this same sky by orthogonality, while (11) bounds the integrated error because $\|f\|_1\le1$. All the error estimates were independent of the array and the deletion order. Hence
$$
          S(L,N)\le\exp(-.06052 H+o(H)).
$$
The RMS is bounded by the maximum over pairs. Since $H/\sqrt L\to1$ at $N=\lceil L^{3/2}\rceil$, this proves (1).

**Checks.** The accompanying programs verify the numerical margins and test the identities in finite examples. The proof uses only inequalities and exact cancellations. The dimension and error statements hold asymptotically, without an effective threshold on $L$. The construction allows arbitrarily close distinct pulsars and does not assert stability of numerical orthogonalization. It gives no converse construction for arrays attaining this rate.

### Relation to prior work

- [Proposal #3388](https://github.com/OpenRSI-Foundation/physics-commons/issues/3388) gives the problem conventions and the order of the exponent.
- [Titov #3466](https://github.com/OpenRSI-Foundation/physics-commons/issues/3466) used total-order truncation for pairs on a small cap. We use total order in §4 with a different expansion and overlapping error profiles.
- [Zhang and Cui #3474](https://github.com/OpenRSI-Foundation/physics-commons/issues/3474) gives the complex tangent formula, Chebyshev localization and the earlier lower bound. The present proof uses the whole sphere, a graph on close pulsars and simultaneous removal of two complex poles.
- [Solution #12682](https://github.com/OpenRSI-Foundation/physics-commons/issues/12682) concerns the opposite inequality. Its upper bound on the exponent does not enter this proof.
