---
title: "Radial stability and the mass maximum of spherical one-node Proca (massive spin-1 vector) boson stars with central amplitude up to 0.4756"
author: "Michaël Perreault"
description: "A computer-assisted proof of a smooth branch of spherical one-node Proca stars, of an enclosure of their maximum mass, and of the exact change of radial stability at that maximum."
date: "2026-12-25"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "One-node Proca stars with central amplitude up to 0.4756"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    \numberwithin{theorem}{section}\numberwithin{lemma}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Proca stars are self-gravitating lumps of a complex massive vector field. We study the static, spherically symmetric family in four dimensions whose time component has one node, that is, one zero. Earlier results on this family are numerical, and a search of the web and of arXiv abstracts in December 2026 found no existence theorem for it. Let $\mu$ be the field mass, $M_{\mathrm{Pl}}$ the Planck mass, and $f_0$ the central amplitude, which is the value of the time component at the centre. Let $M$ be the total mass of the star and $Q$ its conserved particle number, the Noether charge. In units $4\pi G=\mu=1$ we prove that a real-analytic branch of such stars exists for every $f_0\in(0,0.4756]$, that the time component has exactly one node and the radial component none, and that every star on the branch is gravitationally bound, $M<\mu Q$. The mass has exactly one critical point on the branch, at $f_0^{\mathrm c}\in[0.132438,0.132464]$, and its maximum satisfies $M_{\max}\in[1.0581152,\,1.0581159]\,M_{\mathrm{Pl}}^2/\mu$. We reduce charge-preserving radial perturbations to a self-adjoint two-channel Sturm-Liouville problem, whose number of unstable modes equals the number of zeros of an explicit Jacobian of the static family. Hence the spectrum is strictly positive for $f_0<f_0^{\mathrm c}$, zero is a simple eigenvalue at $f_0^{\mathrm c}$, and exactly one exponentially growing mode exists for $f_0^{\mathrm c}<f_0\le 0.4756$. The proof is computer-assisted, in directed-rounding binary64 arithmetic. The statements concern radial perturbations of the spherical family only.

**Keywords.** Proca stars, boson stars, Einstein-Proca equations, radial stability, maximum mass, turning point, computer-assisted proof, interval arithmetic.

*Version 1.0.1, 2026-12-25. DOI: [10.5281/zenodo.25641771](https://doi.org/10.5281/zenodo.25641771). CC BY 4.0.*

# Introduction {#sec.intro}

A boson star is a stationary, localized solution of general relativity coupled to a massive complex field. The scalar case goes back to Kaup [Kau68]; its mass has a maximum, about $0.633\,M_{\mathrm{Pl}}^2/\mu$, at which radial stability is lost [Gle88, GW89, LP89, SS90, Kai21]. Brito, Cardoso, Herdeiro and Radu [BCHR16] found the analogous solutions for a complex massive vector field and named them Proca stars. They computed the spherical family numerically, found a maximum mass of about $1.058\,M_{\mathrm{Pl}}^2/\mu$, and established perturbative stability for a subset of the spherical solutions. Sanchis-Gual, Herdeiro, Radu, Degollado and Font [SHRDF17] evolved spherical Proca stars in the full nonlinear equations and found that stability changes at the maximum mass. Later work studied critical points and radial stability of spherical bosonic stars numerically [SBH24], the non-relativistic limit and its linear stability [CDDPRS26, DHL26], and excited states [JA24]. Visinelli [Vis21] and Liebling and Palenzuela [LP23] review the wider subject. We treat the field without self-interaction; for the quartic case see Minamitsuji [Min18].

Two facts fix the scope of this paper. First, in the spherical Proca family with the fewest nodes, the time component has one node. We call it the *one-node family*; it is often called the spherical ground state. Second, it is not the state of least energy among all static Proca stars: a prolate, non-spherical family has lower energy [HRSSC24]. The theorems below are about the spherical family and about radial perturbations. They say nothing about non-radial decay.

For scalar stars, Bizoń and Wasserman proved existence [BW00], and the companion result [Per26] gives certified radial stability and instability across the Kaup mass. For Proca stars, a search of the web and of arXiv abstracts in December 2026 found no existence theorem and no computer-assisted proof for Einstein-Proca solitons.

**Units and equations.** We set $\mu=1$ and $4\pi G=1$, and write masses as $G M\mu$, which is $M$ in units of $M_{\mathrm{Pl}}^2/\mu$. The action density of the complex field $\mathcal A$ is $-\tfrac14F\bar F-\tfrac12\mathcal A\bar{\mathcal A}$ with $F=d\mathcal A$, and
$$
ds^2=-N\,dt^2+A\,dr^2+r^2d\Omega^2,\qquad A=\Big(1-\frac{2m}{r}\Big)^{-1},\qquad H=\sqrt{A/N}.
$$
The usual form $-\sigma^2(1-2m/r)dt^2$ corresponds to $\sigma=\sqrt{AN}$. The static ansatz is $\mathcal A=e^{-iwt}(f\,dt+ig\,dr)$. We fix time by $N(0)=1$, so $w$ is the frequency seen by the central observer, and
$$f_0=f(0)$$
is the amplitude of the field seen by that observer. Tables in the literature often normalise time at infinity instead; amplitudes must be converted before comparison. The frequency at infinity is $\omega=w/\sigma_\infty$, where $\sigma_\infty=\lim\sigma$. The mass is $M=\lim m$ and $Q$ is the Noether charge, normalised so that $\mu Q$ is the mass of the same number of free quanta.

```{=latex}
\begin{theorem}[Branch of bound one-node Proca stars]\label{thm.branch}
There is a real-analytic map $f_0\mapsto w(f_0)$ on $(0,0.4756]$ such that for every $f_0$ in this interval the regular solution of the static spherical Einstein-Proca equations with central data $(f_0,w(f_0))$ exists for all $r\ge0$, is asymptotically flat, and has the following properties.
\begin{enumerate}[label=(\arabic*)]
\item $f$ and $g$ decay exponentially, and $0<\omega<1$.
\item $f$ has exactly one zero on $(0,\infty)$, and it is simple. The function $g$ has no zero on $(0,\infty)$.
\item $M<\mu Q$.
\item The solution is locally unique among solutions with a controlled tail. Write $\varepsilon=f_0^{2/3}=(2i+1)/128+s/64$ with an integer $0\le i\le38$ and $|s|\le\tfrac12$. Let $\hat\gamma_i$ be the polynomial of degree 10, and $D_i$ the class $D$ of Lemma \ref{lem.tail}, whose coefficients and constants are listed for slab $i$ in the archived records (Section \ref{sec.cert}). At the same $f_0$, no other $w$ with $|w^2-1-\varepsilon\hat\gamma_i(s)|<0.038\cdot2^{-20}\,\varepsilon$ gives a solution whose tail on $\sqrt\varepsilon\,r\ge14$ lies in $D_i$.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-branch
label: PROVED
certificate: [results/certificate_part_a.txt, results/certificate_part_b.txt]
-->

```{=latex}
\begin{theorem}[Certified maximum mass]\label{thm.mass}
Along the branch of Theorem \ref{thm.branch}, $M$ has exactly one critical point $f_0^{\mathrm c}$. The mass is strictly increasing on $(0,f_0^{\mathrm c}]$ and strictly decreasing on $[f_0^{\mathrm c},0.4756]$, and
\begin{gather*}
f_0^{\mathrm c}\in[0.132438,\,0.132464],\qquad \omega_{\mathrm c}\in[0.873547,\,0.873633],\\
M_{\max}=M(f_0^{\mathrm c})\in[1.0581152,\,1.0581159]\;M_{\mathrm{Pl}}^2/\mu .
\end{gather*}
\end{theorem}
```

<!-- statement
id: thm-mass
label: PROVED
certificate: [results/certificate_part_a.txt, results/certificate_part_b.txt]
-->

The third theorem uses the self-adjoint operator $\mathcal L$ of Section \ref{sec.puls}. Charge-preserving radial perturbations $v=(v_1,v_2)$ of a star satisfy $H^2\partial_t^2v+\mathcal Lv=0$, so a mode $e^{-i\Omega t}$ solves $\mathcal Lv=\Omega^2H^2v$.

```{=latex}
\begin{theorem}[Radial stability and instability]\label{thm.stab}
Let $\Omega_0^2$ be the infimum of the spectrum of $\mathcal L v=\Omega^2H^2v$ in $L^2((0,\infty),H^2dr)^2$. The essential spectrum is $[\sigma_\infty^2(1-\omega)^2,\infty)$, which is strictly positive, and:
\begin{enumerate}[label=(\arabic*)]
\item if $0<f_0<f_0^{\mathrm c}$, then $\Omega_0^2>0$: the star is strictly linearly stable;
\item if $f_0=f_0^{\mathrm c}$, then $\Omega_0^2=0$, and it is a simple eigenvalue;
\item if $f_0^{\mathrm c}<f_0\le0.4756$, then $\Omega_0^2<0$. It is a simple eigenvalue and the only non-positive point of the spectrum: the star has exactly one exponentially growing mode, with rate $|\Omega_0|$.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-stab
label: PROVED
certificate: [results/certificate_part_a.txt, results/certificate_part_b.txt]
-->

The amplitude $f_0=0.4756$ is where the computation stops. Figure 1 shows the mass and the charge along the branch.

![The one-node Proca family against the central amplitude $f_0$. (a) Mass $M$ and charge $\mu Q$. The open circle marks the maximum mass, $1.05812\,M_{\mathrm{Pl}}^2/\mu$. (b) Fractional binding energy $1-M/(\mu Q)$, which is positive on the whole range. The dashed line in both panels is the critical amplitude $f_0^{\mathrm c}$, where radial stability is lost.](figures/fig1_mass_charge.png)

<!-- audio-description
Two panels. On the left, mass and charge rise steeply with central amplitude, peak near 0.13, and fall slowly; the charge stays above the mass. On the right, the fractional binding energy is positive throughout and peaks near 2.75 percent.
-->

The method is as follows. The dual variable $P$ of Section \ref{sec.bg} turns the static system into a regular first-order shooting problem. A rigorous Taylor integrator carries a whole slab of the branch at once, as a polynomial in the parameters, and a fixed point argument closes the problem at infinity. Section \ref{sec.puls} derives the pulsation operator and Section \ref{sec.index} turns its index into a zero count for a Jacobian, which Section \ref{sec.cert} certifies.

# The static system in a dual variable {#sec.bg}

For a spherical field $\mathcal A=A_t\,dt+A_r\,dr$ put $P=r^2(\partial_rA_t-\partial_tA_r)/\sqrt{NA}$. The Proca equations are then equivalent to
$$
A_t=\frac{P'}{r^2H},\qquad A_r=\frac{H\,\dot P}{r^2}, \tag{2.1}
$$
together with the definition of $P$, and the Lorenz condition holds automatically. The stress tensor has
$$
\rho=\frac{1}{2r^4}\Big(\frac{|P'|^2}{A}+\frac{|\dot P|^2}{N}+|P|^2\Big),\qquad
p_r=\frac{1}{2r^4}\Big(\frac{|P'|^2}{A}+\frac{|\dot P|^2}{N}-|P|^2\Big),\qquad
T_{tr}=\frac{\mathrm{Re}(P'\overline{\dot P})}{r^4}.
$$

For the static ansatz $P=e^{-iwt}p(r)$ with $p$ real, we write $y=A_t$ and $S=2m$, and the equations become the first-order system
$$
p'=r^2Hy,\qquad y'=\frac{p\,(\sigma-w^2H)}{r^2},\qquad
\sigma'=\frac{\sigma}{r^3}\big(p'^2+H^2w^2p^2\big), \tag{2.2}
$$
$$
S'=\frac{1}{r^2}\Big(\frac{p'^2}{A}+\frac{w^2p^2}{N}+p^2\Big),\qquad A=\frac{1}{1-S/r},\qquad H=\frac A\sigma .
$$
Moreover $f=y$ and $g=-wHp/r^2$. So the zeros of $f$ are those of $y$, the critical points of $p$, and the zeros of $g$ are those of $p$. The charge is $Q=\int_0^\infty wHp^2r^{-2}dr$.

Regular solutions satisfy $p=\tfrac13f_0r^3+O(r^5)$, $y(0)=f_0$, $\sigma(0)=1$, $S(0)=0$. They form a two-parameter analytic family in $(f_0,w)$, since (2.2) has a regular singular point at the origin. A star is a member of the family with $p\to0$ at infinity.

**Rescaling.** As $f_0\to0$ the stars become large and dilute. We remove this limit by
$$
r=\varepsilon^{-1/2}x,\qquad f_0=\varepsilon^{3/2},\qquad w^2=1+\varepsilon\gamma,\qquad S=\varepsilon^{1/2}\mathsf m(x),\qquad p=p(x),
$$
and set $y=\varepsilon^{3/2}\,w\,\mathsf y/(1+\varepsilon\mathsf h)$, where $wH=1+\varepsilon\mathsf h$. With $n=1-\varepsilon\mathsf m/x$, $A=1/n$, $\sigma^{-2}=1-\varepsilon\mathsf d$, $q=A\big(\gamma-\mathsf d(1+\varepsilon\gamma)+\mathsf m/x\big)$ and $W=1+\varepsilon q$,
$$
\begin{aligned}
\mathsf m'&=(W+1)\frac{p^2}{x^2}+\varepsilon n x^2\mathsf y^2,&
\mathsf d'&=2(1-\varepsilon\mathsf d)A\Big(\frac{Wp^2}{x^3}+\varepsilon n x\mathsf y^2\Big),\\
p'&=x^2\mathsf y,&
\mathsf y'&=-\varepsilon A\Big(\frac{\mathsf m}{x^2}-\frac{p^2}{x^3}\Big)\mathsf y-\frac{Aqp}{x^2}.
\end{aligned} \tag{2.3}
$$
This system is analytic in $(\varepsilon,\gamma)$ up to and including $\varepsilon=0$, where it is the spherical Newtonian problem. The integrator also carries $\mathsf h$ and a variable $\mathsf b$ with $\mathsf b(0)=0$ and
$$
\mathsf b'=\frac{p^2}{x^2}(q-2\mathsf h)+nx^2\mathsf y^2 .
$$
Then, with $\mathsf m_\infty=\lim \mathsf m$ and so on,
$$
M=\tfrac12\varepsilon^{1/2}\mathsf m_\infty,\qquad M-\mu Q=\tfrac12\varepsilon^{3/2}\mathsf b_\infty,\qquad \omega^2=(1+\varepsilon\gamma)(1-\varepsilon\mathsf d_\infty). \tag{2.4}
$$
The difference $M-\mu Q$ is therefore integrated directly and no cancellation occurs at small $\varepsilon$. The covered range $\varepsilon\in(0,39/64]$ corresponds to $f_0\le(39/64)^{3/2}=0.47569\ldots$, slightly above the claimed bound.

# The pulsation operator {#sec.puls}

Perturb a star radially as
$$
P=(p+u)\,e^{i(\theta-wt)},\qquad A\to A+\delta A,\qquad N\to N+\delta N,
$$
with $u,\theta$ real functions of $(t,r)$. The linearized momentum constraint is $\partial_t(\delta A/A)=(2/r^3)\big(p'\partial_tu-wp^2\partial_r\theta\big)$. This suggests a potential $Y$ with
$$
\partial_tY=\frac{p^2\,\partial_r\theta}{r^2H},\qquad
\frac{\delta A}{A}=\frac{2}{r^3}\big(p'u-w\,r^2H\,Y\big). \tag{3.1}
$$

```{=latex}
\begin{lemma}[Meaning of $Y$]\label{lem.Y}
With the definition above the Hamiltonian constraint holds identically, and $Y'=-\delta(wHp^2/r^2)$ for the perturbed charge density, including the shift of $w$ by $-\partial_t\theta$. In particular a regular perturbation with $Y(0)=0$ and $Y\to0$ at infinity preserves the total charge.
\end{lemma}
```

<!-- statement
id: lem-Y
label: PROVED
certificate: [results/verify_bg.txt, results/puls.txt, results/zeromode.txt]
-->

```{=latex}
\begin{proof}
Conservation of the Noether current of $P$ reads $\partial_t\big(\mathrm{Im}(\bar P\dot P)H/r^2\big)=\partial_r\big(\mathrm{Im}(\bar PP')/(r^2H)\big)$, up to one common sign. Linearizing, the right side is $\partial_r(p^2\partial_r\theta/(r^2H))=\partial_tY'$, and the left side is minus the time derivative of the perturbed charge density. So $\partial_t\big(Y'+\delta(wHp^2/r^2)\big)=0$. For a perturbation proportional to $e^{-i\Omega t}$ with $\Omega\ne0$ this quantity, which does not depend on time, must vanish, and that is the formula for $Y'$. For $\Omega=0$ the perturbation is a static variation, $Y$ is given by the second equation of (3.1), and the formula follows from (2.2) directly. Substituting this formula and (3.1) in the linearized Hamiltonian constraint, and using (2.2), gives zero.
\end{proof}
```

The formula for $Y'$ gives $\partial_t\theta=r^2Y'/(Hp^2)+w\,\delta H/H+2wu/p$. The remaining equations are the wave equation for $u$ and $(p^2/(r^2H))\partial_r\partial_t\theta=\partial_t^2Y$. The radial Einstein equation expresses $\partial_r(\delta H/H)$ and $\delta H$ drops out of the final system. With the new unknowns
$$
v_1=\frac{u}{r\sqrt H},\qquad v_2=\frac{rY}{p\sqrt H},
$$
which are well defined because $p>0$, one finds
$$
H^2\partial_t^2v+\mathcal Lv=0,\qquad \mathcal Lv=-v''+Bv'+\big(V+\tfrac12B'\big)v,\qquad
B=2wH\begin{pmatrix}0&1\\-1&0\end{pmatrix}. \tag{3.2}
$$
Here $V$ is symmetric. With $\eta=p'/r^2$, which equals $Hy$ by (2.2), its entries are
$$
\begin{aligned}
V_{11}={}&-\frac{A^2p^4}{4r^6}+\frac{A^2p^2}{2r^4}-\frac{A^2}{4r^2}+\frac{3Ap^2\eta^2}{2r^2}+\frac{5Ap^2}{2r^4}+\frac{3Ap\eta}{r}-\frac{3A\eta^2}{2}+A-\frac{3A}{2r^2}+\frac{15}{4r^2}\\
&+w^2H^2\Big(3-\frac{Ap^4}{2r^6}+\frac{Ap^2}{2r^4}\Big),\\
V_{12}={}&2wH\Big(\frac{r^2\eta}{p}-\frac1r+\frac{Ap\eta}{r^2}-\frac{Ap^2}{r^3}-\frac{Ap^3\eta}{r^4}\Big),\\
V_{22}={}&-\frac{A^2p^4}{4r^6}+\frac{A^2p^2}{2r^4}-\frac{A^2}{4r^2}-\frac{Ap^2\eta^2}{2r^2}+\frac{Ap^2}{2r^4}-\frac{Ap\eta}{r}+\frac{A\eta^2}{2}-A+\frac{A}{2r^2}-\frac{1}{4r^2}\\
&-\frac{4r\eta}{p}+\frac{2r^4\eta^2}{p^2}+w^2H^2\Big(1+\frac{3Ap^4}{2r^6}-\frac{3Ap^2}{2r^4}\Big).
\end{aligned} \tag{3.3}
$$

The entries follow from (3.1) by substitution. As a consistency check, the zero-frequency solutions of Lemma \ref{lem.jac}, which come from the static system alone, satisfy $\mathcal Lv=0$ with this potential identically.

```{=latex}
\begin{lemma}[Self-adjointness and essential spectrum]\label{lem.sa}
For every star of Theorem \ref{thm.branch} the operator $H^{-2}\mathcal L$ is essentially self-adjoint on $C_c^\infty(0,\infty)^2$ in $L^2(H^2dr)^2$, bounded below, with essential spectrum $[\sigma_\infty^2(1-\omega)^2,\infty)$.
\end{lemma}
```

<!-- statement
id: lem-sa
label: PROVED
-->

```{=latex}
\begin{proof}
Symmetry holds because $B$ is antisymmetric, so that $Bv'+\tfrac12B'v=\tfrac12\big(Bv'+(Bv)'\big)$ is formally symmetric, and $V$ is symmetric. At the origin $p\sim f_0r^3/3$ and $r^3\eta/p=rp'/p\to3$, which gives $V_{11}=2/r^2+O(1)$ and $V_{22}=6/r^2+O(1)$, while $V_{12}=O(r^{-1})$. The indicial exponents are $2,-1$ and $3,-2$. Only two of the four solutions are square integrable, so the origin is of limit point type. At infinity $A\to1$, $H\to\sigma_\infty^{-1}$, and $r^2\eta/p=p'/p\to-\kappa$ with $\kappa=\sqrt{1-\omega^2}$, because $p$ decays exponentially at the rate $\kappa$. The coefficients are therefore bounded near infinity, which gives the limit point type there. Hardy's inequality makes the form of $\mathcal L$ bounded below.

By Weyl's theorem the essential spectrum is that of the limiting constant-coefficient system, whose symbol, with $wH\to\omega$, is
\[
(k^2+\kappa^2)I+\begin{pmatrix}4\omega^2&2\omega(ik-\kappa)\\-2\omega(ik+\kappa)&0\end{pmatrix}.
\]
Its trace is $2(k^2+1+\omega^2)$ and its determinant is $(k^2+1-\omega^2)^2$. Hence its eigenvalues are $(\sqrt{1+k^2}\pm\omega)^2$, whose infimum over $k$ is $(1-\omega)^2$. Division by $H^2\to\sigma_\infty^{-2}$ gives the claim.
\end{proof}
```

Measured in time at infinity, the threshold is $\Omega_{\mathrm{phys}}=\Omega/\sigma_\infty=1-\omega$, the energy needed to free one quantum.

# The index as a zero count {#sec.index}

```{=latex}
\begin{lemma}[Jacobian]\label{lem.jac}
Let $p(r;f_0,w)$ and $S(r;f_0,w)$ be the regular two-parameter static family. The solutions of $\mathcal Lv=0$ regular at the origin are spanned by the two parameter derivatives of the family. As long as $p>0$, the determinant of this $2\times2$ frame is a nowhere vanishing function times $\partial(p,S)/\partial(f_0,w)$ at fixed $r$.
\end{lemma}
```

<!-- statement
id: lem-jac
label: PROVED
certificate: [results/zmcheck.txt]
-->

```{=latex}
\begin{proof}
Let $\delta$ be a parameter derivative. It solves the linearized equations with $u=\delta p$ and $\theta=-t\,\delta w$, so that $\partial_r\partial_t\theta=0$. Therefore $(u,Y)$ solves the system at zero frequency, where, by (3.1),
\[
Y=\frac{1}{wr^2H}\Big(p'\,\delta p-\frac{r^3}{2}\frac{\delta A}{A}\Big),\qquad \frac{\delta A}{A}=\frac{A\,\delta S}{r}.
\]
Both $v_1$ and $v_2$ have the regular behaviour $r^2$ and $r^3$ at the origin, and the two derivatives are independent because the frame determinant is not identically zero (Lemma \ref{lem.origin}). The space of regular solutions has dimension two. In the determinant of $(\delta_ip,Y_i)$ the term $p'\delta p$ cancels, which leaves $-\tfrac{A}{2wH}\,\partial(p,S)/\partial(f_0,w)$. The change from $(u,Y)$ to $v$ multiplies by $1/(pH)$.
\end{proof}
```

In the rescaled variables, $\partial/\partial\varepsilon$ at fixed $r$ is $\partial_\varepsilon+\tfrac{x}{2\varepsilon}\partial_x$. So the sign of the Jacobian is that of
$$
J=U\,\partial_\gamma\mathsf m-Z\,\partial_\gamma p,\qquad U=2\varepsilon\,\partial_\varepsilon p+xp',\qquad Z=2\varepsilon\,\partial_\varepsilon\mathsf m+\mathsf m+x\mathsf m'. \tag{4.1}
$$

```{=latex}
\begin{lemma}[Origin]\label{lem.origin}
As $x\to0$, $J=\tfrac{\varepsilon}{45}x^8+O(x^{10})$.
\end{lemma}
```

<!-- statement
id: lem-origin
label: PROVED
certificate: [results/origin_lemma.txt]
-->

```{=latex}
\begin{proof}
From (2.3), $p=\tfrac13x^3-\tfrac{\varepsilon^2+\gamma}{30}x^5+O(x^7)$ and $\mathsf m=\tfrac{\varepsilon}{3}x^3-\tfrac{2(3\varepsilon^3+\varepsilon\gamma-1)}{45}x^5+O(x^7)$. Therefore $\partial_\gamma p=-\tfrac{x^5}{30}+\cdots$, $\partial_\gamma\mathsf m=-\tfrac{2\varepsilon x^5}{45}+\cdots$, $U=x^3+\cdots$ and $Z=2\varepsilon x^3+\cdots$, since $2\varepsilon\partial_\varepsilon(\varepsilon/3)+\varepsilon/3+\varepsilon=2\varepsilon$. The coefficient of $x^8$ is $-\tfrac{2\varepsilon}{45}+\tfrac{2\varepsilon}{30}=\tfrac{\varepsilon}{45}$.
\end{proof}
```

```{=latex}
\begin{lemma}[Index]\label{lem.index}
Along the branch, the number of negative eigenvalues of $\mathcal L v=\Omega^2H^2v$, with multiplicity, equals the number of zeros of $J$ on $(0,\infty)$, each counted with the dimension of the kernel of the frame. At a simple zero this dimension is one.
\end{lemma}
```

<!-- statement
id: lem-index
label: PROVED
-->

```{=latex}
\begin{proof}
Let $K$ be the rotation with $K'=\tfrac12BK$ and $K(0)=1$, and put $v=K\tilde v$. Then $\mathcal Lv=K\big(-\tilde v''+K^{\top}(V+\tfrac14B^2)K\tilde v\big)$, so the first-order term is removed and the new potential is symmetric. Since $\det K=1$, this change keeps the determinant of a frame, the dimension of its kernel and the Dirichlet condition. For two solutions $\tilde u,\tilde w$ in the regular frame, $\tilde u\cdot\tilde w'-\tilde u'\cdot\tilde w$ is constant and tends to $0$ at the origin, so it vanishes. The regular frame is therefore conjoined, and the standard oscillation theory applies to it.

For $\ell>0$ let $n(\ell)$ be the number of negative eigenvalues of $\mathcal L$ on $(0,\ell)$ with Dirichlet condition at $\ell$. For symmetric systems with a scalar leading part the Dirichlet eigenvalues are continuous and strictly decreasing in $\ell$, by unique continuation, and they are positive for small $\ell$, by Hardy's inequality. So $n(\ell)$ is the sum of $\dim\ker$ of the regular frame over the points of $(0,\ell)$ where its determinant vanishes. This is the Morse index theorem. By Lemma \ref{lem.jac} those points are the zeros of $J$. Since $C_c^\infty(0,\infty)^2$ is a form core, the number of negative eigenvalues on the half line is $\sup\nolimits_\ell n(\ell)$. If the kernel has dimension $k$ at a point, the determinant vanishes there to order at least $k$, so a simple zero has $k=1$.
\end{proof}
```

```{=latex}
\begin{lemma}[Zero modes are mass extrema]\label{lem.zero}
At every star of the branch zero is an eigenvalue of $\mathcal L$ if and only if $dM/df_0=0$ along the branch. It is then simple.
\end{lemma}
```

<!-- statement
id: lem-zero
label: PROVED
-->

```{=latex}
\begin{proof}
A zero mode is regular at the origin, hence of the form $c_1\delta_{\mathrm b}+c_2\partial_\gamma$, where $\delta_{\mathrm b}$ is the derivative along the branch. The function $\delta_{\mathrm b}p$ decays, by the analytic dependence of the decaying solution on the parameter. The Rouch\'e step of Section \ref{sec.cert} shows that the matching functional has a simple zero in $\gamma$ on every slab. Hence $\partial_\gamma p$ is not a decaying solution, and by exponential dichotomy it grows exponentially. So square integrability of $v_1$ forces $c_2=0$. For $\delta_{\mathrm b}$, the formula for $Y$ gives $Y\to-\delta_{\mathrm b}M/\omega$ as $r\to\infty$. If $\delta_{\mathrm b}M\ne0$ then $v_2=rY/(p\sqrt H)$ grows exponentially. If $\delta_{\mathrm b}M=0$ then $Y(r)=\int_r^\infty\delta_{\mathrm b}(wHp^2\varrho^{-2})\,d\varrho$ by Lemma \ref{lem.Y}. This is of the order of $p^2$ up to powers of $r$, so $v_2$ decays exponentially, as does $v_1$.
\end{proof}
```

The limit of $Y$ also gives the first law $\delta M=\omega\,\delta Q$ along the branch, so the charge is extremal exactly where the mass is.

# The certificate {#sec.cert}

## Arithmetic and representation {#sec.arith}

The computation uses only binary64 addition, subtraction, multiplication and division, with the rounding direction $+\infty$ throughout. A lower bound is stored as the negative of an upper bound.

The interval $0\le\varepsilon\le39/64$ is covered by 39 slabs. In slab $i$ we write
$$
\varepsilon=\frac{2i+1}{128}+\frac{s}{64},\qquad \gamma=\hat\gamma_i(s)+2^{-20}\lambda,\qquad |s|\le\tfrac12,
$$
where $\hat\gamma_i$ is a polynomial of degree 10 that approximates the branch. It comes from a non-rigorous fit followed by a Newton adjustment at run time, and nothing is assumed about its quality. Its eleven coefficients are exact binary64 numbers, listed for each slab in the archived records. All quantities are analytic functions of $(s,\lambda)$ on the closed bidisc $|s|\le1$, $|\lambda|\le1$. They are represented by a polynomial of degree 10 in $s$ and 2 in $\lambda$ plus a ball in the Wiener algebra of absolutely convergent power series. The bidisc is twice as large in $s$ as the range that is used, so derivatives in $\varepsilon$ follow from Cauchy estimates.

## Integration from the origin to $x=14$ {#sec.orig}

On $0\le x\le\tfrac14$ we use the power series in $x^2$ to order 26, with an a priori bound on a larger complex disc for the remainder. After that, a Taylor method of order 26 in $x$ is used with steps from $1/32$ to $5/32$. At each step an a priori enclosure on a complex disc of radius four times the step is verified by the contraction principle, in the manner of Lohner [Loh87], and the geometric remainder is added to the ball. The result is an enclosure of the regular solution, analytic in $(x,s,\lambda)$, on $[0,X]$ with $X=14$.

## Closing the problem at infinity {#sec.tail}

Put $z=p/x$, let $k_0$ be a number near $\kappa/\sqrt\varepsilon$ on the slab, and let $k'=k_0/2$. The field equation takes the form $z''=az'+bz$, where
$$
a=-\varepsilon A\mathcal G,\qquad b=\frac{2}{x^2}+\frac ax-Aq,\qquad \mathcal G=\frac{\mathsf m}{x^2}-\frac{p^2}{x^3}. \tag{5.1}
$$

```{=latex}
\begin{lemma}[Tail]\label{lem.tail}
Let $0<T\le1$, and let $D$ be the set of analytic $(z,z',\mathsf m,\mathsf d)$ on $[X,\infty)\times\{|s|\le1,|\lambda|\le T\}$ with $|z|\le Re^{-k'(x-X)}$, $|z'|\le R_1e^{-k'(x-X)}$, and $\mathsf m,\mathsf d$ within $\delta_m,\delta_d$ of their values at $X$. If the integral operator below maps $D$ into a set at positive distance from the boundary of $D$, then for each parameter value the system has exactly one solution in $D$ with the given $z(X),\mathsf m(X),\mathsf d(X)$, and this solution is analytic in $(s,\lambda)$.
\end{lemma}
```

<!-- statement
id: lem-tail
label: PROVED
certificate: [results/certificate_part_a.txt, results/certificate_part_b.txt]
-->

```{=latex}
\begin{proof}
Write $z''-k_0^2z=E$ with $E=az'+(b-k_0^2)z$ and invert the left side with the kernel that decays at infinity and vanishes at $X$. If $|E|\le E_0e^{-k'(x-X)}$, then
\[
|z|\le\Big(|z(X)|+\frac{E_0}{k_0^2-k'^2}\Big)e^{-k'(x-X)},\qquad \big|z'(X)+k_0z(X)\big|\le\frac{E_0}{k_0+k'},
\]
and $|z'|\le k_0|z|+E_0(k_0+k')^{-1}e^{-k'(x-X)}$. The equations for $\mathsf m$ and $\mathsf d$ are integrated directly. This defines a holomorphic map of the bounded domain $D$ of a complex Banach space with weighted norms. When its image lies strictly inside $D$, the theorem of Earle and Hamilton [EH70] gives a unique fixed point, to which the iterates converge uniformly. Limits of analytic iterates are analytic.
\end{proof}
```

The program verifies strict inequalities $R^{\mathrm{new}}<R$, $R_1^{\mathrm{new}}<R_1$, $\delta_m^{\mathrm{new}}<\delta_m$ and $\delta_d^{\mathrm{new}}<\delta_d$. It also checks $k'X\ge1$ on every slab, so that $xe^{-k'(x-X)}$ and $xe^{-2k'(x-X)}$ decrease for $x\ge X$; the bounds on the tail that carry a factor $x$ use this. A regular solution is a star with tail in $D$ exactly when $\Phi(s,\lambda)=X\big(z'(X)+k_0z(X)\big)$, computed from the left, equals the corresponding tail functional, which is bounded by $XE_0/(k_0+k')$.

The next lemma follows the Jacobian (4.1) along the tail. Consider a star of the branch, with real parameters and with its tail in $D$. Let $k'X\ge1$, put $R_2=R_1+R/X$, so that $|p'|\le R_2\,x\,e^{-k'(x-X)}$, and let $A$, $W$, $|q/A|$, $|\mathcal G|$ stand for upper bounds of these quantities on the tail. Put
$$
\zeta=-\partial_\gamma z,\quad e_*=1+\varepsilon\gamma,\quad d_*=1+\varepsilon\big(|\mathsf d(X)|+\delta_d\big),\quad n_*=1+\frac{\varepsilon(|\mathsf m(X)|+\delta_m)}{X},\quad c_*=1+\frac1{k'X}.
$$
For $a_1,a_2>0$ define
$$
\begin{aligned}
A_1&=\frac{\varepsilon A^2a_1}{X},\qquad w_1=a_2e_*+\frac{a_1}{X}+\frac{d_*}{\zeta(X)},\qquad q_1=A_1\Big|\frac qA\Big|+Aw_1,\\
\theta_1&=\frac{\varepsilon q_1R^2}{2k'}+\frac{2(W+1)R}{k'}+\frac{\varepsilon^2a_1R_2^2}{2k'X}+2\varepsilon n_*R_2c_*,\\
\theta_2&=\frac2X\Big[\frac{\varepsilon a_2(AWR^2+\varepsilon R_2^2)}{2k'}+d_*\Big(\frac{(A_1W+\varepsilon Aq_1)R^2}{2k'}+\frac{2AWR}{k'}+2\varepsilon R_2c_*\Big)\Big],\\
\alpha&=\varepsilon\Big(A_1|\mathcal G|+A\Big(\frac{a_1}{X^2}+\frac{2R}X\Big)\Big),\qquad \beta=\frac\alpha X+2AA_1\Big|\frac qA\Big|+A^2w_1.
\end{aligned}
$$

```{=latex}
\begin{lemma}[Jacobian on the tail]\label{lem.jtail}
Suppose that $\zeta(X)>0$ and $\zeta'(X)>0$, that $b\ge b_{\min}>0$ on $[X,\infty)$, and that $a_1,a_2$ satisfy
\[
\frac{|\partial_\gamma\mathsf m(X)|}{\zeta(X)}+\theta_1<a_1,\qquad \frac{|\partial_\gamma\mathsf d(X)|}{\zeta(X)}+\theta_2<a_2,\qquad \alpha R_1+\beta R<b_{\min}.
\]
Then on $[X,\infty)$ the function $\zeta$ is positive, increasing and unbounded, $|\partial_\gamma\mathsf m|\le a_1\zeta$ and $|\partial_\gamma\mathsf d|\le a_2\zeta$. Let $Z_X=\mathsf m(X)+2\varepsilon\,\frac{d}{d\varepsilon}\mathsf m(X)$, with the derivative taken along the branch, and put
\[
U_*=192\,\varepsilon R+XR_1+R,\qquad \delta_Z=192\,\varepsilon\,\delta_m+\delta_m+X\big((W+1)R^2+\varepsilon n_*R_2^2\big).
\]
If $|Z_X|>\delta_Z+a_1U_*$, then $J$ has no zero on $[X,\infty)$ and has the sign of $Z_X$ there.
\end{lemma}
```

<!-- statement
id: lem-jtail
label: PROVED
certificate: [results/certificate_part_a.txt, results/certificate_part_b.txt]
-->

```{=latex}
\begin{proof}
Let $[X,x_1)$ be the largest interval on which $\zeta'>0$. On it $\zeta\ge\zeta(X)>0$. As long as $|\partial_\gamma\mathsf m|\le a_1\zeta$ and $|\partial_\gamma\mathsf d|\le a_2\zeta$, the formulas for $A$, $q$ and $\mathcal G$ give
\[
|\partial_\gamma A|\le A_1\zeta,\qquad |\partial_\gamma(q/A)|\le w_1\zeta,\qquad |\partial_\gamma q|\le q_1\zeta,\qquad |\partial_\gamma\mathcal G|\le\Big(\frac{a_1}{X^2}+\frac{2R}X\Big)\zeta .
\]
The explicit derivative $1-\varepsilon\mathsf d$ of $q/A$ in $\gamma$ is at most $d_*\le d_*\zeta/\zeta(X)$. Now differentiate the equations for $\mathsf m'$ and $\mathsf d'$ in (2.3) with respect to $\gamma$ and integrate from $X$. We use $p^2/x^2=z^2$, $\mathsf y=p'/x^2$, $\partial_\gamma p'=-(\zeta+x\zeta')$, and, since $\zeta$ increases,
\[
\int_X^xe^{-k'(\xi-X)}\zeta\,d\xi\le\frac{\zeta(x)}{k'},\qquad \int_X^xe^{-2k'(\xi-X)}\zeta\,d\xi\le\frac{\zeta(x)}{2k'},\qquad \int_X^xe^{-k'(\xi-X)}\zeta'\,d\xi\le\zeta(x).
\]
The result is $|\partial_\gamma\mathsf m(x)|\le|\partial_\gamma\mathsf m(X)|+\theta_1\zeta(x)<a_1\zeta(x)$, and in the same way $|\partial_\gamma\mathsf d(x)|<a_2\zeta(x)$. The inequalities are strict, so by continuity both bounds hold on all of $[X,x_1)$.

The equation $z''=az'+bz$ gives
\[
\zeta''=a\zeta'+b\zeta-\big(\partial_\gamma a\,z'+\partial_\gamma b\,z\big),\qquad \big|\partial_\gamma a\,z'+\partial_\gamma b\,z\big|\le(\alpha R_1+\beta R)\zeta<b_{\min}\zeta .
\]
Hence $\zeta''>a\zeta'$ on $[X,x_1)$. If $x_1$ were finite, then $\zeta'(x_1)=0$, and the same bounds at $x_1$ would give $\zeta''(x_1)>0$, which is impossible at the first zero of a positive function. So $x_1=\infty$. The coefficient $a$ is integrable, so $\zeta''>a\zeta'$ keeps $\zeta'$ above a positive constant, and $\zeta$ is unbounded.

The derivative along the branch differs from $\partial_\varepsilon$ by a multiple of $\partial_\gamma$. This adds the same multiple of $\partial_\gamma p$ to $U$ and of $\partial_\gamma\mathsf m$ to $Z$, and $J$ is unchanged. We therefore take $U$ and $Z$ with the derivative along the branch. Since $-\partial_\gamma p=x\zeta$,
\[
\frac{J}{x\zeta}=Z+\frac Ux\,\frac{\partial_\gamma\mathsf m}{\zeta}.
\]
Along the branch the tail is analytic for $|s|\le1$. By the Schwarz-Pick inequality a function bounded by $C$ there has derivative at most $\tfrac43C<\tfrac32C$ for $|s|\le\tfrac12$, and $d\varepsilon=ds/64$. So $2\varepsilon\,d/d\varepsilon$ costs at most a factor $2\cdot64\cdot\tfrac32\,\varepsilon=192\,\varepsilon$. As $U/x=2\varepsilon\,\frac{d}{d\varepsilon}z+xz'+z$, this gives $|U/x|\le U_*$. It also gives $|Z-Z_X|\le\delta_Z$, because $\mathsf m-\mathsf m(X)$ is bounded by $\delta_m$. Both estimates use that $xe^{-k'(x-X)}$ and $xe^{-2k'(x-X)}$ decrease. Hence $|J/(x\zeta)-Z_X|\le\delta_Z+a_1U_*<|Z_X|$.
\end{proof}
```

The program finds $a_1,a_2$ by iteration and then verifies all the hypotheses for whole slabs, with $\varepsilon$ in $U_*$ and $\delta_Z$ replaced by its largest value on the slab.

## Existence, uniqueness and gluing {#sec.glue}

Write $\Phi=L\lambda+\cdots$, where $L$ is the coefficient of $\lambda$. The program finds $T<T_U$ such that, for $\tau=T$ and for $\tau=T_U$, on $|\lambda|=\tau$ the term $|L|\tau$ exceeds the sum of all other coefficients of $\Phi$, its ball, and the bound on the tail functional. In that bound every datum at $X$, including the value of $\gamma$, is taken over the whole disc $|\lambda|\le\tau$. By Rouché's theorem, for each complex $s$ with $|s|\le1$ there is exactly one zero $\lambda_*(s)$ in $|\lambda|<T_U$, and it lies in $|\lambda|<T$. Uniqueness here refers to solutions whose tail lies in the class $D$ for the disc $|\lambda|\le T_U$. In that class $X=14$, and $R$ starts at $1.5\sup|z(X)|$ and $R_1$ at $k_0R$. The constants $R,R_1,\delta_m,\delta_d$ are then enlarged in small steps until the integral operator maps $D$ strictly into itself. The final constants, with $k'$ and the half width $2^{-20}T_U$, are listed for each slab in the archived records. The zero $\lambda_*$ is analytic in $s$, and it is real for real $s$ by conjugation symmetry. On the 39 slabs $T$ is between $4\cdot10^{-3}$ and $4.7\cdot10^{-2}$ and $T_U$ is between $3.8\cdot10^{-2}$ and $0.42$, in units of $2^{-20}$ in $\gamma$. At common endpoints of consecutive slabs the program checks that the zero of one slab lies in the uniqueness disc of the next, so the pieces join into one real-analytic branch.

## Signs along the branch {#sec.signs}

Each slab is divided into 16 cells in $s$, and the Taylor polynomials in $x$ are evaluated on them.

- *Profile.* On $[0,X]$, $\mathsf y$ is positive up to a cell where it has a simple descending zero, and negative after it. The function $p$ is positive on $(0,x_p]$ for some $x_p$ after that node, with $q<0$ from there on. The sign of $q$ on $[x_p,X]$ is checked through $q/A=\gamma-\mathsf d(1+\varepsilon\gamma)+\mathsf m/x$, which is enclosed on whole subcells from the enclosures of $\mathsf d$ and $\mathsf m$. In terms of $p$ the field equation reads $p''=(2/x+a)p'+(-Aq)p$. Its last coefficient $-Aq$ is positive for $x\ge x_p$: on $[x_p,X]$ because $q<0$, and on the tail because the program checks a positive lower bound there. If $p$ vanished at some $x_1>x_p$, then, since $p\to0$ at infinity, the maximum principle would give $p=0$ on $[x_1,\infty)$, a contradiction. Hence $p>0$ everywhere. For $x\ge x_p$ the fourth equation of (2.3), multiplied by its positive integrating factor, then shows that $\mathsf y$ times that factor is strictly increasing with limit $0$, so $\mathsf y<0$ there.
- *Binding.* The enclosure of $\mathsf b_\infty$ is negative on every cell; its upper bound ranges from $-1.67$ on the first slab to $-0.0092$ on the last.
- *Mass.* Along the branch, $\dfrac{d(M^2)}{d\varepsilon}=\tfrac14\mathsf m_\infty Z_\infty$ with $Z_\infty=\mathsf m_\infty+2\varepsilon\,\mathsf m_\infty'(\varepsilon)$. The program proves $Z_\infty>0$ on slabs 0 to 15, $Z_\infty<0$ on slabs 17 to 38, and $dZ_\infty/d\varepsilon<0$ on slab 16.
- *Jacobian.* On every slab except slab 16 the program certifies the sign of $J$ on $(0,\infty)$: near the origin through Lemma \ref{lem.origin} and a positive bound for the next term, then step by step up to $X$, then on the tail. There Lemma \ref{lem.jtail} applies, and its hypotheses are checked in interval arithmetic.

The program reports success for a slab only if every one of these checks passes on the whole slab. All 39 slabs pass, and the proofs below use only these certified statements. Figure 2 shows three members of the branch; the node of $f$ is visible in panel (a).

![Background profiles for three central amplitudes, computed numerically for illustration; they are not part of the proof. (a) The time component $f/f_0$ has exactly one node. (b) The absolute value of the radial component, which has no node for $r>0$.](figures/fig2_profiles.png)

<!-- audio-description
Two panels of radial profiles for a dilute star, the star near maximum mass, and a dense star. The time component starts at one, crosses zero once, and returns to zero from below. The radial component starts at zero, rises to a single hump, and decays without crossing zero.
-->

These profiles illustrate the single-node and nodeless sign structure certified across the branch.

# Proofs of the theorems {#sec.proofs}

**Proof of Theorem \ref{thm.branch}.** The gluing step gives the analytic branch for $\varepsilon\in(0,39/64]$, and $f_0=\varepsilon^{3/2}$ is an analytic change of parameter there. The tail lemma gives exponential decay of $p$, hence of $f$ and $g$, and finite limits of $\mathsf m$ and $\mathsf d$. For the frequency, put $q_\infty=\gamma-\mathsf d_\infty(1+\varepsilon\gamma)$, the limit of $q$. Then (2.4) reads $\omega^2=(1+\varepsilon\gamma)(1-\varepsilon\mathsf d_\infty)=1+\varepsilon q_\infty$. The tail check gives a positive lower bound for $-Aq$ on $[X,\infty)$, so $q_\infty<0$ and $\omega^2<1$. Both factors are positive: $1+\varepsilon\gamma=w^2>0$, and $1-\varepsilon\mathsf d$ equals $1$ at the origin and solves a linear homogeneous first-order equation whose coefficient is integrable on $(0,\infty)$, so its limit is positive. Hence $0<\omega^2<1$. Parts (2) and (3) are the profile and binding checks, with (2.4). Part (4) is the uniqueness of $\lambda_*$ in $|\lambda|<T_U$ within the class $D$, since $T_U>0.038$ on every slab. $\square$

**Proof of Theorem \ref{thm.mass}.** By the mass check, $Z_\infty$ has exactly one zero on the branch. It lies in slab 16 and is simple. Bisection on the sign of $Z_\infty$ gives
$$
\varepsilon_{\mathrm c}\in[0.259822579698,\;0.259855137506],\qquad M_{\max}^2\in[1.11960781925,\;1.11960908737].
$$
The lower end of the second interval is the value of $M^2$ at the midpoint of the first, and the upper end adds a bound for the variation of $M^2$ over it. Outward rounding of the square roots and of $\varepsilon_{\mathrm c}^{3/2}$ gives the theorem. $\square$

**Proof of Theorem \ref{thm.stab}.** The essential spectrum is Lemma \ref{lem.sa}, and it is positive since $\omega<1$.

*Direct slabs.* For $0<\varepsilon\le\tfrac14$, slabs 0 to 15, $J>0$ on $(0,\infty)$, so the index is $0$ by Lemma \ref{lem.index}. For $\tfrac{17}{64}\le\varepsilon\le\tfrac{39}{64}$, slabs 17 to 38, $J$ has exactly one zero and it is simple, so the index is $1$.

*The critical slab.* On $[\tfrac14,\tfrac{17}{64}]$ zero is an eigenvalue only at $\varepsilon_{\mathrm c}$, by Lemma \ref{lem.zero}. The index is the number of negative directions of the form of $\mathcal L$, and it is the same with or without the weight $H^2$. So we consider $\mathcal L$ in $L^2(dr)^2$, with form domain $H^1_0(0,\infty)^2$ for every $\varepsilon$. At the origin the coefficients of $r^{-2}$ in $V_{11}$ and $V_{22}$ are the constants $2$ and $6$, while $V_{12}$ has a term in $r^{-1}$ that depends on $\varepsilon$. Hence for $\varepsilon,\varepsilon_0$ in the slab the coefficients $B$ and $V$ at $\varepsilon$ and at $\varepsilon_0$ differ by at most $C|\varepsilon-\varepsilon_0|(1+1/r)$, uniformly in $r$; for $r^2\eta/p=p'/p$ this follows from its Riccati equation. By the Cauchy-Schwarz and Hardy inequalities $\int_0^\infty|v|^2r^{-1}dr\le2\|v\|\,\|v'\|$, so the difference of the two forms is bounded relative to the form at $\varepsilon_0$, with a relative bound of order $|\varepsilon-\varepsilon_0|$. The operators are therefore continuous in the norm resolvent sense [Kat95, Theorem VI.3.6]. Their essential spectra start at $(1-\omega)^2$, which stays above a positive constant on the slab, so the index can change only where zero is an eigenvalue. It is therefore $0$ on $[\tfrac14,\varepsilon_{\mathrm c})$ and $1$ on $(\varepsilon_{\mathrm c},\tfrac{17}{64}]$.

*Conclusion.* For $\varepsilon<\varepsilon_{\mathrm c}$ there is no negative eigenvalue, zero is not an eigenvalue, and the essential spectrum is positive. Hence $\Omega_0^2>0$. At $\varepsilon_{\mathrm c}$, a negative eigenvalue would persist for nearby smaller $\varepsilon$, so there is none, and zero is a simple eigenvalue by Lemma \ref{lem.zero}. For $\varepsilon>\varepsilon_{\mathrm c}$ there is exactly one negative eigenvalue $\Omega_0^2$, with eigenfunction $\varphi$, zero is not an eigenvalue, and $e^{|\Omega_0|t}\varphi$ solves the linearized equations. $\square$

In case (1) the conserved energy $\tfrac12\int\big(H^2|\partial_tv|^2+\langle v,\mathcal Lv\rangle\big)dr$ controls both $\|\partial_tv\|$ and $\|v\|$, so linear perturbations of finite energy stay bounded for all time.

![(a) The zero of $J$ on the unstable part of the branch. Each bar is one slab: its width is the range of $\varepsilon$ and its height is the certified enclosure of the position of the zero. (b) The lowest eigenvalue of the pulsation problem, computed numerically. Panel (b) is an illustration and not part of the proof. The dashed line in both panels is the critical value $\varepsilon_{\mathrm c}$.](figures/fig3_index.png)

<!-- audio-description
Two panels against the parameter epsilon. On the left the zero of the Jacobian exists only beyond the critical value and moves inward as epsilon grows. On the right the numerically computed lowest squared frequency is positive below the critical value, crosses zero there, and is negative beyond it.
-->

The eigenvalues in Figure 3(b) are computed directly from the operator, without the Jacobian. Their sign change is near $\varepsilon=0.2598$, inside the certified interval for $\varepsilon_{\mathrm c}$.

# Certified values and checks {#sec.results}

Four checks support the certificate. None of them is an assumption of the proof.

1. *Independent integration.* A separate program integrates (2.2) in the physical variables with 30 digits, solves the shooting problem, and compares mass, charge, frequency, binding and nodes with the enclosures on all 39 slabs. No value fell outside its enclosure.
2. *Algebra.* The constraint equations, the potential (3.3), the charge identity of Lemma \ref{lem.Y} at zero frequency, the Jacobian lemma and Lemma \ref{lem.origin} were verified with exact computer algebra.
3. *Sabotage controls.* Twelve deliberate faults were put into the program one at a time. Each faulty run stops at the gate named in advance, and the correct program passes on the same slabs.
4. *Edges of the hypotheses.* A separate floating-point program tested 1347 points at or near the edges of the hypotheses of the lemmas and theorems, for example $\varepsilon$ down to $10^{-7}$, both sides of every slab boundary, and both sides of $\varepsilon_{\mathrm c}$. It found no counterexample. This is a numerical search, not a proof.

Every decimal bound printed by the program is rounded outward. All bounds quoted in this paper were compared with the hexadecimal endpoints in exact rational arithmetic.

The numerical value of about $1.058$ in [BCHR16] agrees with Theorem \ref{thm.mass}.

\needspace{18\baselineskip}

Table 1 lists certified enclosures at the centres of selected slabs.

| $\varepsilon$ | $f_0$ | $M$ | $\mu Q$ | $\omega$ |
|:-----------|:---------|:--------------------|:--------------------|:----------------------|
| 0.0078125 | 0.00069 | [0.31984, 0.31985] | [0.32044, 0.32045] | [0.994316, 0.994317] |
| 0.0546875 | 0.01279 | [0.75429, 0.75430] | [0.76304, 0.76305] | [0.963187, 0.963188] |
| 0.1171875 | 0.04012 | [0.95551, 0.95552] | [0.97530, 0.97531] | [0.928736, 0.928737] |
| 0.1796875 | 0.07617 | [1.03350, 1.03351] | [1.06039, 1.06040] | [0.901058, 0.901060] |
| 0.2421875 | 0.11919 | [1.05716, 1.05718] | [1.08691, 1.08692] | [0.878961, 0.878962] |
| 0.2578125 | 0.13090 | [1.05810, 1.05811] | [1.08797, 1.08798] | [0.874189, 0.874190] |
| 0.2734375 | 0.14298 | [1.05760, 1.05761] | [1.08740, 1.08742] | [0.869688, 0.869689] |
| 0.3515625 | 0.20845 | [1.04000, 1.04001] | [1.06688, 1.06690] | [0.850838, 0.850839] |
| 0.4453125 | 0.29716 | [1.00065, 1.00066] | [1.02015, 1.02016] | [0.834849, 0.834850] |
| 0.5234375 | 0.37870 | [0.96213, 0.96214] | [0.97373, 0.97374] | [0.825787, 0.825789] |
| 0.6015625 | 0.46657 | [0.92261, 0.92262] | [0.92569, 0.92570] | [0.819719, 0.819721] |

: Certified enclosures at slab centres. The amplitude $f_0=\varepsilon^{3/2}$ is rounded.

The archived output gives the endpoints in hexadecimal binary64. In particular
$$
M_{\max}^2\in[\texttt{0x1.1e9e9e380f875p+0},\ \texttt{0x1.1e9eb37e85a91p+0}].
$$

# Concluding remarks {#sec.concluding}

On the certified range, the one-node spherical Proca family has one mass maximum, and it is exactly there that radial stability changes. The stable side has a strictly positive spectrum, and the unstable side has one growing mode. The mechanism is the same as for scalar stars, but the operator is a genuine two-channel system with a first-order coupling, and the count of unstable modes comes from a $2\times2$ Jacobian instead of a scalar oscillation argument.

The theorems concern linear radial perturbations, the range $f_0\le0.4756$, and uniqueness of the frequency near the computed value among solutions with a controlled tail. Radial stability is not energy minimality: the non-spherical family of [HRSSC24] has lower energy.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/proca-vector-boson-star (DOI: 10.5281/zenodo.25641771). The folder `code/` contains the certificate `proca_cert.c`, its seed coefficients `proca_seed.h`, the replay script `replay.sh`, the independent check `mpcheck.py`, the sabotage controls `sabotage.py`, the audit of the printed bounds `audit_bounds.py`, the edge search `boundary_scan.py`, and the algebra scripts `verify_bg.py`, `puls.py`, `zeromode.py`, `zmcheck.py` and `origin_lemma.py`. The script `lowest_mode.py` computes the numerical eigenvalues of Figure 3(b), which are not part of the proof. The folder `results/` contains their outputs. In the certificate records the line `GHAT` of a slab gives the coefficients of $\hat\gamma_i$, and the line `CLASS` gives the constants of the class $D_i$. The independent check made 311 comparisons and found no violation. The file `code/replay_record.txt` records the replay with the SHA-256 values of the outputs. The command `sh replay.sh <existing build directory>` rebuilds the program at both optimization levels, audits the machine code, runs all slabs and compares the outputs. It takes about three minutes with two processes.

The program is strict C99. The build flags are `-std=c99 -O2 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin`. The disassembly has no fused multiply-add, no hardware square root, no x87 instruction, and no link to the mathematical library. The outputs of the builds at `-O0` and `-O2` are byte for byte identical.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Richard Brito, Vitor Cardoso, Carlos A. R. Herdeiro and Eugen Radu, whose discovery and numerical study of the spherical family in *Proca Stars: gravitating Bose-Einstein condensates of massive spin 1 particles*, Phys. Lett. B 752 [BCHR16], is the starting point for the branch, the mass bracket and the stability theorem proved here.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, figures, literature search, drafting and internal review.

# References {#sec.references .unnumbered}

**[BCHR16]** R. Brito, V. Cardoso, C. A. R. Herdeiro, and E. Radu, *Proca Stars: gravitating Bose-Einstein condensates of massive spin 1 particles*, Phys. Lett. B **752** (2016), 291-295, arXiv:1508.05395.

**[BW00]** P. Bizoń and A. Wasserman, *On existence of mini-boson stars*, Commun. Math. Phys. **215** (2000), 357-373, doi:10.1007/s002200000307, arXiv:gr-qc/0002034.

**[CDDPRS26]** E. Chávez Nambo, G. Diaz-Andrade, A. Diez-Tejedor, E. Preciado-Govea, A. A. Roque, and O. Sarbach, *Linear stability of nonrelativistic Proca stars*, Phys. Rev. D **113** (2026), 064037, arXiv:2512.04376.

**[DHL26]** A. Diez-Tejedor, C. Herdeiro, C. Lazarte, E. Radu, A. A. Roque, N. Sanchis-Gual, and E. dos Santos Costa Filho, *Relativistic and Newtonian Proca Stars: A Tale of Two Limits*, Class. Quantum Grav. **43** (2026), 205009, arXiv:2606.13785.

**[EH70]** C. J. Earle and R. S. Hamilton, *A fixed point theorem for holomorphic mappings*, in *Global Analysis*, Proc. Sympos. Pure Math. **16**, Amer. Math. Soc., Providence, R.I., 1970, 61-65.

**[Gle88]** M. Gleiser, *Stability of boson stars*, Phys. Rev. D **38** (1988), 2376-2385, doi:10.1103/PhysRevD.38.2376.

**[GW89]** M. Gleiser and R. Watkins, *Gravitational stability of scalar matter*, Nucl. Phys. B **319** (1989), 733-746, doi:10.1016/0550-3213(89)90627-5.

**[HRSSC24]** C. A. R. Herdeiro, E. Radu, N. Sanchis-Gual, N. M. Santos, and E. dos Santos Costa Filho, *The non-spherical ground state of Proca stars*, Phys. Lett. B **852** (2024), 138595, arXiv:2311.14800.

**[JA24]** C. Joaquin and M. Alcubierre, *Proca stars in excited states*, arXiv:2411.09032 (2024).

**[Kai21]** B. Kain, *Boson stars and their radial oscillations*, Phys. Rev. D **103** (2021), 123003, doi:10.1103/PhysRevD.103.123003, arXiv:2106.01740.

**[Kat95]** T. Kato, *Perturbation Theory for Linear Operators*, reprint of the 2nd ed., Classics in Mathematics, Springer, Berlin, 1995, doi:10.1007/978-3-642-66282-9.

**[Kau68]** D. J. Kaup, *Klein-Gordon Geon*, Phys. Rev. **172** (1968), 1331-1342, doi:10.1103/PhysRev.172.1331.

**[Loh87]** R. J. Lohner, *Enclosing the solutions of ordinary initial and boundary value problems*, in E. Kaucher, U. Kulisch, and Ch. Ullrich (eds.), *Computer Arithmetic: Scientific Computation and Programming Languages*, B. G. Teubner, Stuttgart, 1987, 255-286.

**[LP23]** S. L. Liebling and C. Palenzuela, *Dynamical boson stars*, Living Rev. Relativ. **26** (2023), 1, doi:10.1007/s41114-023-00043-4, arXiv:1202.5809.

**[LP89]** T. D. Lee and Y. Pang, *Stability of mini-boson stars*, Nucl. Phys. B **315** (1989), 477-516, doi:10.1016/0550-3213(89)90365-9.

**[Min18]** M. Minamitsuji, *Vector boson star solutions with a quartic order self-interaction*, Phys. Rev. D **97** (2018), 104023, doi:10.1103/PhysRevD.97.104023, arXiv:1805.09867.

**[Per26]** M. Perreault, *Radial stability of four-dimensional mini-boson stars across the Kaup mass*, 2026, doi:10.5281/zenodo.25620866.

**[SBH24]** N. M. Santos, C. L. Benone, and C. A. R. Herdeiro, *Radial stability of spherical bosonic stars and critical points*, JCAP **06** (2024), 068, arXiv:2404.07257.

**[SHRDF17]** N. Sanchis-Gual, C. Herdeiro, E. Radu, J. C. Degollado, and J. A. Font, *Numerical evolutions of spherical Proca stars*, Phys. Rev. D **95** (2017), 104028, arXiv:1702.04532.

**[SS90]** E. Seidel and W. Suen, *Dynamical evolution of boson stars: Perturbing the ground state*, Phys. Rev. D **42** (1990), 384-403, doi:10.1103/PhysRevD.42.384.

**[Vis21]** L. Visinelli, *Boson Stars and Oscillatons: A Review*, Int. J. Mod. Phys. D **30** (2021), no. 15, 2130006, arXiv:2109.05481.
