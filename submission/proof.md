---
title: "Transverse gradients and traveling-wave rigidity near first-shell Euler shears"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-13660, partial result"
---

# What is established

Use probability area $d\mu=dx\,dy/(2\pi)^2$ on the square torus, $R(a,b)=(b,-a)$ and zero-mean velocity
$$
 u_w=R\nabla(-\Delta)^{-1}w,\qquad
 \partial_t\omega+\operatorname{div}(\omega u_\omega)=0 .
$$
Vorticities have mean zero. By translations, rotations of the square and scaling amplitude and time, the unequal-amplitude equilibria in [PC-13660](https://openrsi.foundation/openrsi-physics/commons/p/PC-013660/) can be written
$$
 W=\cos x+b\cos y,\qquad 0\le b<1,\qquad \gamma=1-b .
$$

Elgindi [1,2] asks about individual stability. Wang, Zhu and Zuo [3, Theorem 1.4] report individual instability for both amplitudes nonzero by traveling waves, with passage to equal amplitudes by approximation. Their Remark 1.5 explains why their particular waves do not destabilize the shear. We give several obstructions in the remaining shear problem.

* For **any smooth Euler trajectory** starting at $L^2$ distance $\varepsilon$ from $\cos x$ and reaching distance at least a fixed $\eta>0$, at least one of the two endpoint transverse gradients satisfies
$$
 \max_{t=0,T}\|\partial_y\omega(t)\|_p\ge c_{\eta,p}\,
                 \varepsilon^{-2+2/p},\qquad 1<p\le\infty ,           \tag{1}
$$
for sufficiently small $\varepsilon$. No control of intermediate gradients is assumed. We also treat motion of the dominant phase when $0<b<1$.
* For a **bounded-vorticity** trajectory escaping the fixed shear, the flow map must separate points initially on the same vertical line and only $O_\eta(\varepsilon^2)$ apart by a fixed horizontal distance, on a set of longitudes of positive measure. This gives the same lower bound as (1) for the transverse derivative of the horizontal flow map whenever that derivative belongs to $L^p$.
* **Every traveling wave** with $L^2$ profile within $2^{-17}\gamma^3$ of $W$ has speed $c_x=0$, without any smoothness or speed bound. Thus every such wave near a shear preserves its distance to that fixed shear for all time. A quantitative version controls speed by a flux error and applies also to time averages of unsteady profiles.

Neither conclusion settles Lyapunov stability for arbitrary bounded-vorticity perturbations of a shear. Section 3 also shows the limits of an argument using only transport, area preservation, zero mean velocity and the two scalar conservation laws.

# Gradient cost for an arbitrary smooth trajectory

Write the first-shell projection and remainder as
$$
 \omega(t)=A(t)\cos(x-\alpha(t))+B(t)\cos(y-\beta(t))+r(t)
$$
with $A,B\ge0$. For $\|\omega(0)-W\|_2=\varepsilon$ one has, uniformly for all $t$,
$$
 \|r(t)\|_2\le\sqrt2\,\varepsilon,\qquad
 |A(t)-1|+|B(t)-b|=o_b(1)\quad (\varepsilon\downarrow0).              \tag{2}
$$
Indeed $\|\omega\|_2^2-\langle\omega,(-\Delta)^{-1}\omega\rangle$ is conserved by enstrophy and energy, vanishes on the first shell and has weights in $[1/2,1)$ elsewhere. Its initial value is at most $\varepsilon^2$. For the second assertion compare the second and fourth moments of the projections at time $t$ and of $W$. They agree up to $O(\varepsilon)$ by transport of the value distribution. For the fourth moment use a globally Lipschitz function agreeing with the fourth power on $[-4,4]$, which contains the range of $W$ and all the projections for small $\varepsilon$ by enstrophy. The moments of a projection are
$$
 \frac{A^2+B^2}2,\qquad
 \frac38 (A^2+B^2)^2+\frac34 A^2 B^2 .
$$
Thus $A^2,B^2$ stay near the two distinct roots $1,b^2$ of the limiting quadratic and cannot exchange by continuity. In particular $\alpha$ is well defined and continuous modulo $2\pi$.

## A material curve cannot avoid a test graph of the same mean

Lift the $x$ coordinate to $\mathbb R$, leaving $y$ periodic. Let a graph $x=f(y)$ for smooth periodic $f$ be carried by the lifted flow from time $0$ to $T$. Its image intersects every graph $x=g(y)$ with $\int g=\int f$. Indeed, parametrize the evolving curve by $(X,Y)$, with $Y$ increasing by $2\pi$ over a parameter period in the sense of winding number. Then
$$
 \frac{d}{dt}\oint X\,dY
   =\oint (u_1\,dY-u_2\,dX)=\oint d((-\Delta)^{-1}\omega)=0.
$$
If the two essential embedded circles in the cylinder were disjoint, the annulus between them would have positive area equal to the absolute difference of these line integrals by Stokes' theorem. This contradicts equality. In particular, every initial vertical line meets its image. At each intersection the vorticity is the value at a point of the original line.

For $1<p\le\infty$ put $\sigma=(2p-2)/(3p-2)$, interpreted as $2/3$ for $p=\infty$. For smooth $f$ on the circle,
$$
 \|f\|_\infty\le C_p\big(\|f\|_2+
                  \|f\|_2^\sigma\|f'\|_p^{1-\sigma}\big).             \tag{3}
$$
Averaging on a length $h\le1$ gives a bound by $C(h^{-1/2}\|f\|_2+h^{1-1/p}\|f'\|_p)$. Balancing the terms or taking $h=1$ proves (3). Applied on vertical lines, integration in $x$ and Hölder give
$$
 \int\sup_y|r(T,x,y)|\,\frac{dx}{2\pi}
 \le C_p\big(\varepsilon+
             \varepsilon^\sigma\|\partial_y r(T)\|_p^{1-\sigma}\big). \tag{4}
$$
Here $\sigma/2+(1-\sigma)/p\le1$. The same estimate holds initially for $e_0=\omega(0)-W$.

## Proof of (1)

Set $b=0$. At each vertical line the intersection argument gives
$$
 |\cos(x-\alpha(T))-\cos x|
 \le |A(T)-1|+B(T)+\sup_y|r(T,x,y)|+\sup_y|e_0(x,y)|.
$$
For fixed-phase escape of size $\eta$, the $L^2$ norm of the left side is at least $\eta/2$ by (2) for small $\varepsilon$. Its $L^1$ norm is then bounded below since the integrand is at most two. On integrating the right side, the first terms tend to zero and (4) applies to both errors. Since
$\|\partial_y r(T)\|_p\le\|\partial_y\omega(T)\|_p+B(T)$ and $\partial_y e_0=\partial_y\omega(0)$, (1) follows from $\sigma/(1-\sigma)=2-2/p$. In particular along a sequence with uniformly bounded initial transverse gradients the cost must be paid at the final time.

## Extension to motion of the dominant phase

For $0<b<1$, fix $0<\eta\le\frac12\arccos(1-\gamma/2)$. If $\alpha$ first reaches angular distance $\eta$ from zero at $T$, the bound (1) holds with full gradients and a constant also depending on $b$. Indeed, for $|\lambda|\le\gamma/2$ use the two graphs
$$
 x=f_\lambda(y)=\arccos(\lambda-b\cos y),
 \qquad x=f_\lambda(y-\beta(T)).
$$
The second is a translate with the same mean as the first. At an intersection with the transported first graph the initial reference value is $\lambda$, while the final reference with phases $\alpha(T),\beta(T)$ has value $\lambda+\cos(x-\alpha(T))-\cos x$. All these $x$ lie between $2\eta$ and $\pi-2\eta$. The absolute change is at least $\eta\sin\eta$. The amplitude errors tend to zero by (2).

Integrate over $\lambda$ and apply (3) on each graph to $e_0$ and $r(T)$ respectively. Their derivatives along the graphs are bounded by $C_b$ times the full gradients, and the substitution $d\lambda=-\sin x\,dx$ at fixed $y$ bounds the integrated norm powers by the corresponding area integrals up to constants. Thus the proof of (4) applies and gives the claimed estimate. Large motion in the weaker phase $\beta$ is unrestricted.

# A necessary deformation for bounded vorticity

Let $\Phi_T=(X_T,Y_T)$ be the flow map of a Yudovich solution, with no common bound required on the vorticities of different solutions. In the shear case $b=0$ assume
$$
 \|\omega(0)-\cos x\|_2=\varepsilon,\qquad
                  \|\omega(T)-\cos x\|_2\ge\eta>0 .
$$
For sufficiently small $\varepsilon$ there is a set of initial longitudes $x$ of measure at least $c_\eta$ such that on **each** of them there are $y_1,y_2$ with
$$
 \operatorname{dist}(y_1,y_2)\le C_\eta\varepsilon^2,\qquad
 \operatorname{dist}(X_T(x,y_1),X_T(x,y_2))\ge c_\eta .                \tag{5}
$$
Distances are circular. In particular if the horizontal displacement $X_T-x$ in the identity lift has weak $y$ derivative in $L^p$, then
$$
                \|\partial_y X_T\|_p\ge c_{\eta,p}\,
                        \varepsilon^{-2+2/p},\qquad 1<p\le\infty.       \tag{6}
$$
The separation (5) requires no Sobolev assumption on the flow or derivative bound on either vorticity.

**Flow properties.** We use the usual transport and conservation properties of bounded-vorticity solutions [3, §1.1]. Here are details on extending the intersection argument to this class. On a fixed time interval the velocity has a uniform modulus $Cr\log(e/r)$ at distances $r\le1/2$. Indeed the periodic Biot--Savart kernel is $O(1/r)$ with derivative $O(1/r^2)$ near zero, by cutting off the planar logarithmic fundamental solution and solving a smooth periodic remainder equation. Split the difference integral at distance $2r$ and use the derivative bound farther out. The velocity is continuous in time in the uniform norm by $L^2$ continuity and the spatial modulus. The divergent integral of the reciprocal modulus at zero gives uniqueness of trajectories in either time direction. Spatial mollifications of the velocity preserve zero mean and incompressibility, and their flows converge uniformly on the interval by compactness and uniqueness, including in the lift. Indeed for any converging sequence of starting points every subsequential uniform limit of trajectories solves the same limiting initial-value problem. Thus the limiting maps preserve area, and the graph intersections persist by compactness of the initial circles.

For completeness, to check transport in the weak equation, use a smooth final test function carried backward by the mollified flow at scale $\rho$. Its spatial gradient is bounded by $C\exp(C\Delta t\log(e/\rho))$ on a time interval of length $\Delta t$, by the modulus and differentiation of the mollifier. The velocity error is $O(\rho\log(e/\rho))$. For sufficiently short fixed $\Delta t$ the product tends to zero, proving transport by the limiting map on that interval. Concatenation gives $\omega(T)\circ\Phi_T=\omega(0)$ a.e. Consequently the reasoning for (2) still applies by conservation of energy and the value distribution.

**Proof of separation.** Use the continuous function
$$
 Q(x,y)=A(T)\cos(X_T-\alpha(T))+B(T)\cos(Y_T-\beta(T))-\cos x .
$$
By transport, area preservation and (2),
$\|Q\|_2\le(1+\sqrt2)\varepsilon$. No pointwise trace of the vorticity on a material curve is needed. As in the proof of (1), $\cos(x-\alpha(T))-\cos x$ has absolute value bounded below by a positive constant depending on $\eta$ on a set of longitudes of measure bounded below. On each such longitude there is a $y_1$ with $X_T(x,y_1)=x$ modulo $2\pi$. Hence $|Q(x,y_1)|\ge c_\eta$ for small $\varepsilon$ by (2).

On a subset still of measure bounded below, the vertical integral of $|Q|^2$ is at most $C_\eta\varepsilon^2$ by Markov's inequality. An interval from $y_1$ of length a sufficiently large constant times $\varepsilon^2$ therefore contains a $y_2$ where $|Q|\le c_\eta/2$. Since $B(T)=o(1)$ and $A(T)\to1$, the change in the horizontal cosine forces (5). Finally on almost every selected line where the Sobolev hypothesis holds, absolute continuity and Hölder bound the horizontal change by $(C_\eta\varepsilon^2)^{1-1/p}$ times the line $L^p$ norm of $\partial_y X_T$ in unnormalized length. Integrating over longitudes, or using the essential supremum, proves (6).

## What the transport argument alone can prove

The exponents in (1), (5) and (6) are sharp for a larger class of smooth, mean-zero, divergence-free transports whose scalar distributions and scalar kinetic energies $\tfrac12\langle w,(-\Delta)^{-1}w\rangle$ are conserved throughout. This example uses a prescribed velocity. It does **not** demonstrate sharpness or instability for Euler.

Take a smooth nondecreasing step $S$ equal to zero on $(-\infty,0]$ and one on $[1,\infty)$. For $0<\rho<1$ put
$$
 q(y)=-2\pi S(y/\rho)\quad (0\le y\le2\pi),\qquad
 q(y+2\pi)=q(y)-2\pi .
$$
Although the real lift has winding $-1$, its derivative and its phase are smooth and periodic. Use the initial scalar $w_0(x,y)=\cos(x+q(y))$. Its squared distance to $\cos x$ is
$$
 \varepsilon^2=\frac{\rho}{2\pi}
                 \int_0^1[1-\cos(2\pi S(u))]\,du\asymp\rho.
$$
The prescribed velocity $(1+q'(y-t),0)$ has zero spatial mean. Its flow and transported scalar are
$$
 X_t=x+t+q(y)-q(y-t),\qquad Y_t=y,\qquad
 w_t(x,y)=\cos(x-t+q(y-t))=w_0(x-t,y-t).
$$
Thus the scalar is a translate at every time, and at $t=\pi$ it is within $\varepsilon$ of $-\cos x$. On each time slice $\|\partial_y w_t\|_p\asymp\rho^{-1+1/p}$. At $t=\pi$ the two terms of $\partial_y X_t=q'(y)-q'(y-t)$ have disjoint supports, giving the same order. The horizontal position then changes by a full turn across a strip of width $\rho$ on each initial longitude, while its derivative is $O(1/\rho)$, attaining the separation scale in (5). The prescribed velocity has zero second component, whereas the velocity generated by $w_t$ has a nonzero second component by its $x$ dependence. In fact the traveling-wave restriction below excludes this moving scalar profile for Euler when $\rho$ is small.

# Quantitative restriction on traveling waves

We prove a bound that also covers errors in the time-independent profile equation. Let $w\in L^2$ have mean zero, $\delta=\|w-W\|_2\le 2^{-17}\gamma^3$, and $c=(c_x,c_y)$ be any constant. Suppose that
$$
 v=u_w-c,\qquad J=w v+P,\qquad
 \operatorname{div}J=0,\quad\int J\,d\mu=0,\qquad D=\|P\|_{4/3}.
$$
Then
$$
                    |c_x|\le 256\gamma^{-2} D .                       \tag{7}
$$
Indeed, $\int w u_w=0$ by skew-adjointness of each velocity multiplier, so the mean condition just requires $P$ to have mean zero. A traveling wave has $\operatorname{div}(wv)=0$ in distributions in its moving frame, so we may take $P=0$.

## Estimates for a periodic potential

We use $\|u_w\|_2\le\|w\|_2$ and $\|u_w\|_4\le3\|w\|_2$. For the latter apply Hausdorff--Young to each component, followed by Hölder on the Fourier side with $\sum_{k\ne0}|k|^{-4}\le8\sum_{n\ge1}n^{-3}<12$ by grouping in maximum norm. The factor for the vector is at most $\sqrt2\,12^{1/4}<3$.

Testing $\operatorname{div}J=0$ by $\sin x,\sin y$ yields
$$
 |c_x|(1/2-\delta/\sqrt2)\le (2+\delta)\delta+D,\qquad
 b|c_y|/2\le (2+\delta)\delta+D+\delta |c_y|/\sqrt2.                    \tag{8}
$$
Here $Wu_W$ is divergence free, and $\|w u_w-Wu_W\|_1\le(2+\delta)\delta$ since $\|W\|_2\le1$. In particular $|c_x|\le5\delta+3D$. This proves (7) if $D\ge2^{-17}\gamma^3$, so assume $\delta+D\le2^{-16}\gamma^3$.

There is a periodic potential $F\in W^{1,4/3}$ with $R\nabla F=J$. Indeed $R^{-1}J$ is curl free and mean zero, so one can integrate smooth periodic mollifications and pass to the limit by Poincaré's inequality. Compare it with
$$
              F_0=W^2/2+c_y\sin x,\qquad E=F-F_0 .
$$
As $R^{-1}v=\nabla(-\Delta)^{-1}w+(c_y,-c_x)$, the gradient error satisfies
$$
 \begin{aligned}
 \|\nabla E\|_1
 &\le(2+\delta)\delta+(1+\delta)|c_x|+\delta|c_y|
                       +b|c_y|/\sqrt2+D\\
 &\le12(\delta+D)(1+|c_y|)                                          
 \end{aligned}                                                       \tag{9}
$$
by (8). Keeping the term $c_y\sin x$ in $F_0$ allows even unbounded speeds parallel to the shear.

## Separation on two curves

Take $\tau=1$ for $c_y\ge0$, $\tau=-1$ otherwise, and $h=\gamma/8$. Consider two families of graphs, with $0<t<h$,
$$
 x=\tau t,\qquad x=-\tau\arccos(-b\cos y)+t.
$$
They are disjoint even modulo the period since $\arccos(-b\cos y)\in[\gamma,\pi-\gamma]$. The second unshifted graph has slope of absolute value at most one by $b\le1$. On the first family $W\ge7\gamma/8$ and $c_y\sin x\ge0$. On the second, $|W|\le h$ and $c_y\sin x\le-|c_y|(\sqrt{1-b^2}-h)\le-7\gamma|c_y|/8$. Hence the infimum of $F_0$ on the first family exceeds its supremum on the second by at least
$$
                    (3/8)\gamma^2(1+|c_y|).
$$

In each family select one graph on which
$$
 \sup |E-\textstyle\int E\,d\mu|
 \le(2\pi+8\pi^2/h)\|\nabla E\|_1 .                                  \tag{10}
$$
To see this, the difference between the graph average and the global mean is at most $2\pi\|\partial_x E\|_1$, by comparison along horizontal lines at fixed $y$. The oscillation on a graph is at most the integral in $dy$ of twice $|\nabla E|$ there. Averaging this integral over $t$ bounds the average by $8\pi^2\|\nabla E\|_1/h$. These comparisons hold for almost every parameter by Sobolev slicing after the graph coordinate change. Use the continuous one-dimensional representatives on the selected graphs.

By (9), (10) and $24(2\pi+64\pi^2)2^{-16}<1/4$, the two trace ranges of $F$ are separated by at least $\gamma^2(1+|c_y|)/8$. Choose a piecewise linear function $G$ equal to zero on the lower range and one on the upper, with Lipschitz constant at most $8/(\gamma^2(1+|c_y|))$.

## Integrating the relative velocity

Lift $x$ to the line and choose copies of the two graphs with the lower-value graph to the left and the higher-value graph to the right within one horizontal period. On the region between them put $L=G(F)$. Continue by one up to the next copy of the left graph, and extend by $L(x+2\pi,y)=L(x,y)+1$. The traces match, so $L-x/(2\pi)$ is periodic in both variables and belongs to $W^{1,4/3}$. Since $v$ is divergence free in $L^4$, testing by this periodic function gives
$$
                       \int v\cdot\nabla L\,d\mu=-c_x/(2\pi).
$$
On the transition region $v\cdot\nabla F=v\cdot R^{-1}P$, since $v$ is orthogonal to $R^{-1}(wv)$. Elsewhere $\nabla L=0$ almost everywhere in the chosen period. The chain rule and Hölder now give
$$
 |c_x|\le2\pi\,\operatorname{Lip}(G)\,\|v\|_4D
        \le 64\pi\gamma^{-2}D,
$$
using $\|v\|_4\le3(1+\delta)+5\delta+3D+|c_y|\le4(1+|c_y|)$. This proves (7).

# Moving profiles and time averages

For a bounded profile $w$, (7) applies with $P=-\nabla\Delta^{-1}\operatorname{div}(wv)$ and $D\le\|\operatorname{div}(wv)\|_{\dot H^{-1}}$, using $\|f\|_{\dot H^{-1}}=\|\nabla\Delta^{-1}f\|_2$ on mean-zero data. This quantitatively excludes approximate traveling waves with appreciable transverse speed and small profile-equation error.

More generally let $w(t,x,y)=\omega(t,x+c_xt,y+c_yt)$ for a bounded-vorticity Euler solution, and denote time averages over $[0,T]$ by an overbar. If $\|\bar w-W\|_2\le2^{-17}\gamma^3$, then
$$
 |c_x|\le256\gamma^{-2}
  \left(3\,\overline{\|w-\bar w\|_2^2}
                +\frac{\|w(T)-w(0)\|_{\dot H^{-1}}}{T}\right).         \tag{11}
$$
Indeed apply (7) to $\bar w$ with
$$
 P=\overline{(w-\bar w)u_{w-\bar w}}+
                      \nabla\Delta^{-1}\frac{w(T)-w(0)}{T}.
$$
The averaged moving-frame equation gives the divergence condition, the skew identity gives the mean condition, and the velocity $L^4$ bound gives the stated norm estimate. In particular, for a profile periodic in the moving frame the speed in the dominant direction is bounded by a constant times the mean squared shape variation. A general unsteady trajectory need not have either a small accumulated variation or any such periodicity.

# References

1. T. M. Elgindi, [Remark on the Stability of Energy Maximizers for the 2D Euler equation on the torus](https://arxiv.org/abs/2307.12290), discussion following Theorem 1.3.
2. T. M. Elgindi, [Dynamics of Ideal Fluid Flows](https://arxiv.org/abs/2511.16254), §4.3.
3. F. Wang, X. Zhu and B. Zuo, [Stability and instability of first Laplacian eigenstates for the Euler equation on a square 2-torus](https://arxiv.org/abs/2612.33924v1), §1.1, Theorem 1.4 and Remark 1.5. Preprint of December 21, 2026.
