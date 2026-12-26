---
title: "Off-center power constraints improve the inverse-cubic radiative Purcell bound"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-1937"
---

# Result

For a fixed lossy dielectric we exhibit localized conservation constraints whose radiative Purcell upper bound is $O(d^{-3+2s})$ with an explicit $s>0$. Thus an inverse-cubic rate cannot persist under this choice of refinement. We do not prove saturation at a finite value, determine the optimal residual exponent or analyze the exact rate of any previously computed concentric hierarchy.

Use a unit electric dipole at $x_0$, wave number $k>0$, vacuum background and any bounded design volume $\Omega\subset\mathbb R^3$ at distance at least $d$ from $x_0$. Let $D$ be a fixed upper bound for the diameter of $\Omega\cup\{x_0\}$. Allow any pattern of the prescribed scalar dielectric susceptibility $\chi$ and vacuum in the volume. Write
$$
 \chi^{-1}=a-i\gamma,\qquad a>0,\quad \gamma>0,\qquad
 \theta=1+\min(1/4,a/1024),\quad s=\log_2\theta .
$$
Here $a>0$ amounts to positive real susceptibility, and $\gamma>0$ to strictly positive loss. In particular $0<s<1/2$.

**Theorem.** At fixed $k,D,\chi$ and sufficiently small $d$, at most $O(1+\log(D/d))$ off-center subdomains suffice for the localized power-balance relaxation to satisfy
$$
 F_{\rm rad}\le C(k,D,\chi)\,d^{-3+2s}.                              \tag{1}
$$
This holds for the quadratic program, its positive semidefinite lifting and its Lagrange dual upper bound. It holds also after adding these constraints to any existing hierarchy. All new fine subdivisions can be confined to an arbitrarily small fixed neighborhood of the dipole, with constants then allowed to depend on the chosen neighborhood. The exponent uses only $a$, while the constants and onset scale can deteriorate substantially at low loss. The proof also covers $\gamma=0$ if
$$
 h=(1+kD/3)k^2D^2/2\le a/2 .
$$
There is no small-body or small-index restriction at strictly positive loss. The lossless result under this size condition is supplementary.

The subdomains are intersections of the design volume with dyadic shells about the **external source**, together with the exterior remainder. For a ball centered elsewhere these are off-center caps and layers. Each can be subdivided into a fixed number of unequal angular sectors to break axial symmetry as well, since we use only sums of the corresponding constraints. The number of constraints increases as separation decreases.

# Power identities and objective

Use time convention $e^{-i\omega t}$ and polarization units for which the vacuum electric Green operator has kernel
$$
 G(x)=(k^2I+\nabla\nabla^T)\frac{e^{ik|x|}}{4\pi |x|},
$$
with distributional derivatives. Extend polarizations by zero outside $\Omega$ and restrict outputs to $\Omega$. Products $\langle\cdot,\cdot\rangle$ conjugate the first argument. Let $p$ be the unit dipole vector, $f(x)=G(x-x_0)p$, and
$$
 A=\chi^{-1}I-G .
$$
For any actual material pattern the polarization $P$ vanishes in the void and satisfies $AP=f$ in the material. The cluster relaxation of [M, Eq. (2)] imposes only
$$
 \langle P,\mathbf1_S(AP-f)\rangle=0                                  \tag{2}
$$
on the chosen subdomains $S$, both real and imaginary parts. Our convention conjugates the equation in [M]. The proof uses no pointwise constitutive equation for relaxed fields.

For any compactly supported polarization define its outgoing amplitude
$$
 (\mathcal R P)(n)= (I-nn^T)\int_\Omega e^{-ikn\cdot x}P(x)\,dx,
 \qquad n\in S^2.
$$
The dipole alone has amplitude $b(n)=(I-nn^T)p\,e^{-ikn\cdot x_0}$. The radiative Purcell factor is $\|b+\mathcal R P\|_{L^2(S^2)}^2/\|b\|^2$, where $\|b\|^2=8\pi/3$. This follows from the leading outgoing term of the displayed Green kernel. With $H=\operatorname{Im}G=(G-G^*)/(2i)$,
$$
 H=\frac{k^3}{16\pi^2}\mathcal R^*\mathcal R\succeq0,                \tag{3}
$$
by applying $k^2I+\nabla\nabla^T$ to the spherical integral for $\sin(k|x|)/(4\pi |x|)$. The same identity applies to the dipole cross terms.

In particular, the usual formulation as supplied power minus absorption gives the same objective on (2). Summing all cells gives
$$
 \operatorname{Im}\langle f,P\rangle
 =\gamma\|P\|^2+\langle P,HP\rangle .
$$
Writing $p_0=p\delta_{x_0}$, use $G^*p_0=f-2iHp_0$ on the volume. Then
$$
 \operatorname{Im}\langle p_0,GP\rangle-\gamma\|P\|^2
 =\langle P,HP\rangle+2\operatorname{Re}\langle Hp_0,P\rangle,
$$
which is (3) with direct radiation subtracted. This replacement uses only the global quadratic equality, so it is valid also for the lifted bound.

# Two kernel estimates

Write $G=-T+K$, where $T$ is the compression to $\Omega$ of the orthogonal projection onto longitudinal fields in free space. Its Fourier multiplier is $\xi\xi^T/|\xi|^2$. Thus $0\preceq T\preceq I$. The full static distribution, including the contact term, is in $-T$.

For $r=|x|>0$ and $t=kr$, the transverse and radial eigenvalues of $4\pi r^3K(x)$ are
$$
 e^{it}(t^2+it-1)+1,\qquad 2e^{it}(1-it)-2 .
$$
Both vanish at zero. Their derivatives in $t$ have absolute values at most $t+t^2$ and $2t$. Consequently
$$
 \|K(x)\|_{\rm op}\le \frac{k^2(1+kD/3)}{4\pi r}\quad (0<r\le D),
 \qquad \|K\|_{2\to2}\le h.                                        \tag{4}
$$
The second estimate uses the integral of $1/r$ over a ball of radius $D$ and the Schur test. The difference of scalar Green kernels $(e^{ikr}-1)/(4\pi r)$ has bounded first derivative near zero, so its distributional Hessian adds no hidden atom. Also $\operatorname{Im}K=H\succeq0$.

Fix $0<r_0\le D$, to be reduced later. Partition the volume into
$$
 S_j=\{x\in\Omega:r_0 2^{-j-1}<|x-x_0|\le r_0 2^{-j}\},\qquad j\in\mathbb Z .
$$
For $n=|i-j|\ge1$ the static blocks satisfy
$$
 \|\mathbf1_{S_i}T\mathbf1_{S_j}\|\le64\,2^{-3n/2}.                 \tag{5}
$$
For $n=1$ use the projection norm. For $n\ge2$ the interpoint distance is at least a quarter of the larger outer radius $R$. Bound the kernel by $2/(4\pi(R/4)^3)$ and multiply by the geometric mean of the two shell volumes, at most $(4\pi/3)R^3\,2^{-3n/2}$. This proves (5) with room to spare.

# Constructing the multipliers

For positive loss choose $J_*=h/\gamma$. In the stated lossless case take $J_*=0$. Choose an integer
$$
 N\ge\max(1,1024J_*/a).
$$
On each shell put
$$
 W_j=\theta^{-(j-N)_+},\qquad
 J_j=J_* \max(0,\min(1,1-j/N)),\qquad
 M_j=W_j^2+iJ_j .                                                   \tag{6}
$$
Only finitely many shells meet $\Omega$ at $d>0$. All $j\le0$ have common multiplier and can be merged. Equation (2) therefore allows the real scalar constraint $\operatorname{Re}\langle P,M(AP-f)\rangle=0$. We establish the certificate
$$
 \operatorname{Re}\langle P,MAP\rangle\ge (a/4)\|WP\|_2^2 .           \tag{7}
$$

Set $u=WP$. In these variables the operator is
$$
 B=W^{-1}MAW^{-1}
 =(W+iW^{-1}J)\big[(a-i\gamma)I+T-K\big]W^{-1}.
$$
The material term has real part $aI+\gamma JW^{-2}$. We estimate the other terms separately.

**Static terms.** The operator $WTW^{-1}$ differs from the positive operator $T$ by at most
$$
 128\sum_{n\ge1}2^{-3n/2}(\theta^n-1)
 \le 128\sqrt2(\theta-1)<a/4.                                      \tag{8}
$$
Indeed a block at offset $n$ gains at most the relative difference $\theta^n-1$. Sum the block bounds along each diagonal and then over diagonals. The derivative of the geometric series on $1\le\theta\le\sqrt2$ is at most $\sqrt2$.

The real part of $iW^{-1}JT W^{-1}$ is the Hermitian operator $iW^{-1}(JT-TJ)W^{-1}/2$. Its blocks are controlled by
$$
 \frac{|J_i-J_j|}{W_i W_j}\le (J_*/N)n\theta^n .
$$
For unequal $J$ at least one of $i,j$ lies below $N$, where $W=1$. The linear ramp changes by at most $J_*n/N$. Hence this Hermitian part has norm at most
$$
 (64J_*/N)\sum_{n\ge1} n(\theta 2^{-3/2})^n
 \le 128J_*/N\le a/8 .                                             \tag{9}
$$

**Dynamic terms.** Write $O=\mathbf1_{\{|x-x_0|>r_0\}}$ on the design volume. On the exterior-exterior block the dynamic term is $-(1+iJ_*)OKO$. Its Hermitian part is at least $-h O$ by (3) and (4). At positive loss this is compensated by $\gamma JW^{-2}=h$ there. In the lossless case we spend at most $a/2$ of the positive diagonal.

The remaining dynamic blocks together have norm tending to zero as $r_0\downarrow0$, uniformly in $d$. Indeed $W^{-1}\le U(x)=\max(1,(D/|x-x_0|)^s)$. The matrix norm of their kernel is bounded by
$$
 (1+J_*)\,U(x)U(y)\frac{k^2(1+kD/3)}{4\pi|x-y|}
 \mathbf1_{\{\min(|x-x_0|,|y-x_0|)\le r_0\}} .
$$
This majorant tends to zero in square integral on two copies of the ball of radius $D$ about $x_0$. To see integrability, translate the center to zero and split according to $|y|\le|x-y|$ or its complement. Then
$$
 |y|^{-2s}|x-y|^{-2}
 \le |y|^{-2-2s}+|x-y|^{-2-2s},
$$
whose $y$ integral is uniformly bounded since $s<1/2$. The remaining $|x|^{-2s}$ is integrable. Dominated convergence applies, and the Frobenius norm in the Hilbert–Schmidt estimate costs only a factor $\sqrt3$.

For an explicit choice, squaring this bound and integrating over $|x|\le r_0$, $|y|\le D$ and the exchanged region gives a squared Hilbert–Schmidt norm at most
$$
 6(1+J_*)^2 k^4(1+kD/3)^2D^4
 \frac{1+2^{1-2s}}{(3-2s)(1-2s)}\left(\frac{r_0}D\right)^{3-2s}.
$$
Here the $y$ integral uses balls of radii $D$ and $2D$ for the two terms in the preceding inequality. Since $s\le\log_2(5/4)<1/3$, the numerical factor including the fraction is below $25$, and the power of $r_0/D$ is at least two. Thus we can take
$$
 0<r_0\le\min\left(D,\frac{a}{80(1+J_*)k^2(1+kD/3)D}\right).         \tag{10}
$$
The remaining dynamic cost is at most $a/16$. At positive loss, (8) and (9) then leave at least $a/2$. At zero loss (9) is identically zero and (8) costs at most $(\sqrt2/8)a$. Since $1/2-\sqrt2/8-1/16>1/4$, this proves (7) also in that case.

# From the certificate to radiation

For sufficiently small $d$ define $X=\|WP\|$ and $Y=\|W^{-1}\overline M f\|$. Since $J$ vanishes unless $W=1$,
$$
 Y\le(1+J_*)\|W f\|\le C\,d^{-3/2+s}.                              \tag{11}
$$
Indeed $|f|\le C|x-x_0|^{-3}$ by the explicit kernel. Also $W\le C |x-x_0|^s$ on the ball of radius $D$, with constant allowed to depend on the fixed $N,r_0$. Integrating the square with volume measure gives (11). On the other hand
$$
 \|\mathcal R P\|_{L^2(S^2)}\le\sqrt{4\pi}\,\|U\|_{L^2(\Omega)}X
$$
by Cauchy–Schwarz. Thus the direct-plus-scattered radiation satisfies $F_{\rm rad}\le2+C_1 X^2$. The weighted power equality and (7) give $X\le4Y/a$, proving (1).

**Dual and semidefinite bounds.** For every trial field, with no constraints assumed, put $Q(P)=\operatorname{Re}\langle P,M(AP-f)\rangle$. Equation (7) and Young's inequality give
$$
 Q(P)\ge (a/8)X^2-2Y^2/a .
$$
Consequently
$$
 F_{\rm rad}-(8C_1/a)Q(P)\le 2+16C_1Y^2/a^2 .
$$
This is an explicit Lagrange upper certificate using a real linear combination of the given cluster constraints. One may increase the multiplier, for example to $16C_1/a$, if strict coercivity of the dual quadratic form is required. Replacing the constants in the field amplitudes by a common scalar homogenizes the inequality. The resulting positive quadratic form pairs nonnegatively with every positive lifted matrix or positive trace-class moment operator, so the same bound holds without rank one. No strong duality assumption is needed. When using the supplied-power objective, include the global equality from Section 2 in the certificate.

# A variant using only the imaginary part of the cluster identity

The preceding ramp may span very many dyadic levels at low loss. For example $a=1/10$, $\gamma=10^{-4}$, $k=1$, $D=10$ give $\lceil1024J_*/a\rceil=22186666667$. The following variant starts the weights at the outer radius and gives a loss-dependent exponent. It works whenever $\gamma>0$ regardless of the sign of $a$.

Set $r_0=D$, let $C_0=64[1+h+2+2kD+(kD)^2]$, and take
$$
 \theta_0=1+\min(1/4,\gamma/(8C_0)),\qquad W_j=\theta_0^{-j}
 \quad (j\ge0).
$$
For $i\ne j$ the blocks of the full $G$ have norm at most $C_0 2^{-3|i-j|/2}$. For adjacent shells use $1+h$. For the other shells use the argument of (5) with the off-diagonal kernel bound $(2+2kD+(kD)^2)/(4\pi r^3)$, obtained from the radial and transverse eigenvalues. The same series as in (8) gives
$$
 \|W A W^{-1}-A\|\le 2\sqrt2 C_0(\theta_0-1)<\gamma/2.
$$
Since $-\operatorname{Im} A\succeq\gamma I$, this yields
$$
 -\operatorname{Im}\langle P,W^2 A P\rangle
 \ge (\gamma/2)\|WP\|^2.
$$
Taking just the weighted imaginary part of (2) and repeating Section 5 with this coercivity constant proves (1) with $s$ replaced by $\log_2\theta_0$. If spatially weighted tests are allowed directly, this variant needs a single separation-dependent weight. For indicator subdomains it uses the indicated sum over shells. The equivalence of the two radiation objectives also needs the global identity, automatic for a full partition.

# Context and limits

[Physics Commons PC-1937](https://openrsi.foundation/openrsi-physics/commons/p/PC-001937/) asks whether nonconcentric local constraints can tighten a reported $d^{-3}$ radiative divergence. [Chao et al., *Physical limits on electromagnetic response*](https://arxiv.org/abs/2109.05667), Fig. 7 and its discussion, describe the apparent divergence with concentric shells and propose a finer treatment near the dipole. [M] [Molesky, Chao and Rodriguez, *Hierarchical Mean-Field T Operator Bounds on Electromagnetic Scattering*](https://arxiv.org/abs/2008.08168), Eq. (2) and Fig. 2, give the cluster equalities and numerical radial hierarchy.

The change here is the choice of off-center cells and different radial ranges for the two real multipliers. It permits an exponent gain controlled by $\operatorname{Re}(1/\chi)$, even for arbitrarily large bounded bodies with fixed positive loss. The result concerns the exponent as $d\to0$. The proof does not predict an observable improvement at any specified laboratory distance, a uniform lossless limit in a large body, or the effectiveness of a fixed finite number of added cap constraints.
