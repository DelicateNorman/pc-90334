# A power-law distillation guarantee for mixed two-mode Gaussian states

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-90334 / Partial solution / 18 December 2026

## 1. Rate bound

Use the conventions of [1]: vacuum covariance $I$, quadratures ordered by mode, $[q,p]=i$, $\Omega=\bigoplus_{j=1}^2\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$. Undo first moments locally. Let $E=\operatorname{tr}(V)/4-1$, $W=\Lambda V\Lambda$, $\Lambda=\operatorname{diag}(1,1,1,-1)$, and $\nu$ be the smaller symplectic eigenvalue of $W$. Write
$$
 K=-i\Omega,\qquad U=I_2\otimes(1,i)^T/\sqrt2,\qquad
 M=I_2-2U^T(W+I)^{-1}\overline U,\qquad
 p_0=4/\sqrt{\det(V+I)} .
$$
Define $\delta=[-\lambda_{\min}(M)]_+$ and take the positive root $x$ of $2(1-x)=\sqrt2(1+x^2)$. Put
$$
 \alpha=2\log_2[4/(1+x^2)]=3.8263778226\ldots,\qquad
 c=1/(3\cdot 4^{10}).
$$

**Theorem.** For unrestricted two-way LOCC, in ebits per input copy,
$$
 \boxed{\displaystyle D_2(\rho_V)\ \ge\
 c\,p_0(4/9)^{\alpha-1}\delta^\alpha
 \ \ge\
 \frac{4c\,(4/9)^{\alpha-1}}{(2+E)^2}
 \left(\frac{[1-\nu]_+}{4+4E+\nu}\right)^\alpha .} \tag{1}
$$
Thus at bounded energy there is a uniform power law down to the PPT boundary. The proof gives a generally better finite recipe, involving only a qubit filter and a scalar iteration before hashing. The normalized one-excitation deficit $\delta$ can itself be maximized over local symplectic frames: its maximum is $[1-\nu]_+/(1+\nu)$. The vacuum weight can change in that optimization.

**What this adds.** The zero/positive dichotomy follows already from Simon [2] and Giedke et al. [3]. Projection, recurrence and hashing are established tools [1,4–7]. Here the ingredients are an exact low-photon witness for arbitrary quadrature mixing, a stationary **ratio** of the three Bell errors attainable also off the separability threshold, and finite-step control of the yield with no loss in the exponent. We also give five improved lower endpoints for the proposal's specific benchmark intervals (§6). We do not assert optimality over LOCC, a channel record, or equality with the PPT-assisted rate. The exact mixed-state value sought in [1] remains open, including in general for the channel-output family discussed in [8].

## 2. The one-excitation test

In the order $|10\rangle,|01\rangle$, the corresponding principal block of $\rho^{T_B}$ is **exactly** $p_0 M$. To see this, use normalized coherent states with amplitude vector $\beta$ and real center $r=\overline U\beta+U\overline\beta$. Their diagonal expectation on the partial transpose equals that of the original state with Bob's amplitude conjugated. In these units it is
$$
 p_0\exp[-r^T(W+I)^{-1}r].
$$
Indeed the Wigner functions before reflection are normal densities with covariances $V/2,I/2$; integrating their product times $(2\pi)^2$ gives the expression by Gaussian convolution. Equivalently the overlap identity follows by Fourier inversion of the position kernels in the momentum variables. Multiply by $\exp(\beta^\dagger\beta)$ to remove the coherent-state normalizations. The coefficient of $\bar\beta_i\beta_j$ is the stated matrix element by the number expansion. In particular the transpose on $U$ in $M$ matters for phases.


Since $2UU^\dagger=I+K$, the Schur complement gives
$$
 M\succeq0\ \Longleftrightarrow\ \overline M\succeq0
 \ \Longleftrightarrow\ W-K\succeq0
 \ \Longleftrightarrow\ \nu\ge1 .
$$
The last step uses a symplectic diagonalization, which preserves $K$. Thus local projection on the two lowest Fock levels retains a negative partial-transpose eigenvalue whenever the input is NPT. No preliminary choice of axes is required.

In fact by equality of the largest squared singular values of a matrix and its adjoint, applied to $\sqrt2(W+I)^{-1/2}U$,
$$
 \delta=\max_{\|w\|=1}\left[\frac{w^\dagger(K-W)w}{1+w^\dagger Ww}\right]_+. \tag{2}
$$
Suppose $\nu<1$. Then $W-\nu K$ is positive semidefinite and singular. A unit null vector $w$ has $s=w^\dagger K w>0$, with $w^\dagger Ww=\nu s$. Physicality implies $V\succeq\Omega^T V^{-1}\Omega$: take the real block form of $V+i\Omega$ and a Schur complement. Hence $\lambda_{\min}(W)=\lambda_{\min}(V)\ge1/\lambda_{\max}(V)\ge1/(4+4E)$. We get
$$
 \delta\ge\frac{(1-\nu)s}{1+\nu s}\ge\frac{1-\nu}{4+4E+\nu}.
$$
Also $p_0\ge4/(2+E)^2$ by arithmetic-geometric mean.


**Exact frame optimization for (2).** In any frame $W\succeq\nu K$ and $K\preceq I$. For a positive quotient its value is at most $(1-\nu)s/(1+\nu s)\le(1-\nu)/(1+\nu)$, now with $s$ evaluated on the trial unit vector. To attain equality, return to the null vector above. Write $w=(w_A,w_B)$, $s_j=w_j^\dagger(-i\Omega_1)w_j$ with $\Omega_1$ one symplectic block. Physicality before reflection and its conjugate give $\nu(s_A+s_B)\ge|s_A-s_B|$, so both $s_j>0$. The real matrix $H_j=[\Re w_j,\Im w_j]$ has determinant $s_j/2$. Thus
$$
 L_j=\sqrt{s_j/2}\ H_j^{-1},\qquad L=L_A\oplus L_B
$$
are symplectic (in dimension two, determinant one suffices). For $W'=L^{-T}W L^{-1}$ the corresponding null vector $Lw$ is in the $+1$ eigenspace of $K$, giving equality after normalization. This is permissible: $\Lambda L^{-T}\Lambda$ on $V$ is local symplectic and finite for each fixed NPT input. In the PPT case all deficits vanish.

## 3. Converting the deficit to Bell fidelity

Write $p_{ij}=\rho_{ij,ij}$, $p_{00}=p_0$. For a unit eigenvector of $M$ of eigenvalue $-\delta<0$ let $u,v$ be its component magnitudes. The diagonal entries of $p_0 M$ are $p_{10},p_{01}$ and the off-diagonal magnitude is $|\rho_{11,00}|$. The minimizing relative phase must make the cross term negative. After local projection apply the success filters $\operatorname{diag}(1,u)$ at Alice and $\operatorname{diag}(1,v)$ at Bob, and align the pair coherence by a local phase. For joint success probability $p$ including the projection, and conditional overlap $F$ with $\Phi^+$, we have
$$
 \begin{aligned}
 p&=p_0+u^2p_{10}+v^2p_{01}+u^2v^2p_{11},\\
 p(2F-1)&=2uv|\rho_{11,00}|-u^2p_{10}-v^2p_{01}=p_0\delta.
 \end{aligned}\tag{3}
$$
Discard coherences in the Bell basis by averaging common Pauli operations. This preserves $F$.

We record an upper bound on $p$ because increasing the denominator in (3) costs fidelity. Use the coherent-state expansion of §2 without reflection. With $T=[U,\overline U]$ unitary, the exponential after removal of the coherent normalizations has symmetric quadratic matrix
$$
 H=T^T[I-2(V+I)^{-1}]T
$$
in variables $(\bar\beta_1,\bar\beta_2,\beta_1,\beta_2)$, with factor $1/2$ in the exponent. Thus $\|H\|\le1$. Put $A=p_{10}/p_0=H_{13}$, $B=p_{01}/p_0=H_{24}$, $C=H_{12}$, $J=H_{14}$. Collecting the three pairings of four distinct variables yields
$$
 p_{11}/p_0=AB+|C|^2+|J|^2\le1,
$$
since rows one and two give $\max(A^2,B^2)+|C|^2+|J|^2\le1$. Now $0\le A,B\le1$, $u^2+v^2=1$ and $u^2v^2\le1/4$, so $p_0\le p\le9p_0/4$.

## 4. A stationary error ratio with growing fidelity

We prove a qubit lemma: **any Bell diagonal input with excess $d=2F-1>0$ admits rate at least $c\,d^\alpha$**. For $d=1$ keep the pair. Otherwise write the weights in the order $\Phi^+,\Psi^-,\Psi^+,\Phi^-$ as $(F,(1-F)a,(1-F)b,(1-F)e)$ with $a+b+e=1$. Bilateral conjugate Cliffords permute the last three labels freely while fixing the first: Hadamard exchanges $X,Z$ and the phase gate exchanges $X,Y$ up to signs on the Pauli errors. Mixtures of these permutations use shared classical randomness.


For two independent copies with weights $(F,B_1,B_2,B_3)$, use the Deutsch et al. recurrence [4, Eq. (7)]. After opposite quarter turns about $X$, bilateral controlled-NOT and agreeing target $Z$ outcomes, the unnormalized retained weights are
$$
 (F^2+B_1^2,\ 2B_2B_3,\ B_2^2+B_3^2,\ 2FB_1).
$$
Their sum is $S=(F+B_1)^2+(B_2+B_3)^2$. Thus with $t=a+(1-a)d$ the retained fraction **per input** and the excess update are
$$
 m_a(d)=S/2=(1+t^2)/4,\qquad
 T_a(d)=d R_a(d),\qquad R_a(d)=\frac{2(1-a+ad)}{1+t^2}. \tag{4}
$$
At $d=0$ the output error ratios are
$$
 \left(\frac{2be}{1+a^2},\frac{b^2+e^2}{1+a^2},\frac{2a}{1+a^2}\right). \tag{5}
$$
At $0<d<1$ multiply **only the last entry** in (5) by $(1+d)/(1-d)$ and renormalize the triple. If that entry was largest, the maximum increases and the minimum decreases (weakly). A triple of sum one can be randomized into any other triple of sum one whose entries lie between its minimum and maximum: the intersection of this box with the sum plane is the convex hull of the permutations, since at each vertex at least two bounds are saturated.


Set $D=1+x^2$, $z=2x/D$, $y=1-x-z$. Then
$$
 0.24903<x<0.24904,\quad x<y<z<0.47,\qquad
 2yz=xD,\quad y^2+z^2=yD .
$$
Indeed $2(1-x)^2=D^2$ gives $4(1-x)D-8x-D^3=0$ by expansion, giving the first identity; the second follows by summation. So $(x,y,z)$ reproduces itself by (5), and for every strictly positive excess below one we can randomize **back** to these ratios without changing the new excess. To enter the cycle from any Bell input first randomize the errors to $(1,1,1)/3$ and run one round. Its threshold output $(1,1,3)/5$ permits the same reset, hence so does its actual output. This entry costs a factor at most four in yield and gives excess $d_*\ge d$, since $2(1-a+ad)-1-t^2$ for $a=1/3$ is concave and nonnegative at both endpoints.

**Controlling the transient.** For $0\le d\le1/10$,
$$
 R_x(0)=\sqrt2,\qquad R_x(d)\ge4/3,\qquad
 R_x(d)\ge\sqrt2\,e^{-d}.
$$
For the middle bound use numerator $\ge1.50$ and $t\le0.325$. For the last, $\partial_d\ln(1+t^2)\le1$ and the numerator is nondecreasing. Starting at $d_*$ let $M_*$ be the first index at which the excess reaches $1/10$ or higher. This is finite. The sum of all pre-crossing excesses is at most $(1/10)\sum_{j\ge0}(3/4)^j=0.4$. If $M_*\ge1$, the excess at index $M_*-1$ therefore gives
$$
 (\sqrt2)^{M_*-1}\le (1/10)e^{0.4}/d_*.
$$
Since $m_x(d)\ge D/4=(\sqrt2)^{-\alpha}$, the cumulative multiplier up to that crossing is at least $(D/4)d_*^\alpha$, also true for $M_*=0$.


From $1/10$, at most eight more rounds suffice for excess $4/5$. Indeed $T_a$ decreases in $a$ for $d<1$ (weakly) and increases in $d$. For the latter differentiate $d/(1+t^2)$: the numerator of its derivative is $1-t^2+2at\ge0$, and the remaining factor is increasing. Substitution in (4) with $a=24904/10^5$ sends each of the following lower endpoints strictly above its successor:
$$
 0.100,\ 0.139,\ 0.193,\ 0.266,\ 0.360,\ 0.470,\ 0.590,\ 0.710,\ 0.800 .
$$
Once $F\ge0.9$, one-way hashing [5, Theorem 10] yields at least $1-h_2(0.9)-0.1\log_2 3>1/3$ since the marginals are maximally mixed and entropy at fixed fidelity is largest for equal errors. Here $h_2$ denotes binary entropy in bits. Multiplying the entry, transient, eight-round and hashing factors gives $c\,d^\alpha$ or more. In practical evaluations keep the actual multipliers and final entropy, and stop earlier if desired.

**Operational meaning.** Each fixed input needs only finitely many distinct stages before hashing. Starting on $k$ copies, pool successes after each stage, retaining a deterministic quota slightly below expectation, rounded down, and discard one unpaired input as needed. Independent trials on disjoint groups give a product of the specified conditional states given the success flags; ignoring the detailed successful outcomes implements the averaged branch. The probability of missing any quota tends to zero by concentration and a finite union bound. On a miss output a product filler of the required size. With slack also in hashing, any rate strictly below the product is attained with exactly $\lfloor rk\rfloor$ output pairs for large $k$, discarding surplus. The trace norm error is bounded by twice the abort probability plus the successful coding error (vanishing infidelity to a pure target also gives vanishing trace norm). The operations are finite-energy for each input; after the local projection only qubits are required.

Finally (3) gives
$$
 D_2\ge c\,p(2F-1)^\alpha=c(p_0\delta)^\alpha p^{1-\alpha}
 \ge c\,p_0(4/9)^{\alpha-1}\delta^\alpha.
$$
This proves (1) for NPT inputs. For PPT inputs the right side is zero, and $D_2=0$ by separability [2]. The continuous formula (1) itself needs no test for exact equality at the threshold.

## 5. Why this exponent? A restricted optimum

Consider a strictly positive error ratio $(a,b,e)$ with fixed partner $a$, which can be restored by mixing permutations of the output of **one** recurrence at threshold. Suppose the linear gain $R_a(0)>1$. Among such ratios the smallest threshold exponent
$$
 \frac{\ln(4/(1+a^2))}{\ln(2(1-a)/(1+a^2))}
$$
is $\alpha$. This compares the cost per logarithmic gain in the small-excess limit. It does not compare cycles of multiple ratios, larger blocks, lookahead [9], adaptive protocols, or unrestricted LOCC.

To prove it, suppose $0<a<x$, take $b\le e$, put $D_a=1+a^2$, and call the three outputs in (5) $r,s,w$ in order. Then $r\le s\le e(1-a)/D_a<e$. Restoration requires $w\ge e$, and as $w>a$ it also requires $r\le a$. We have $(1-a)/2\le e\le w<1-a$, so $be\ge(1-a-w)w$ by monotonicity of the product on this half-interval. Substitution in $2be\le aD_a$ forces
$$
 4(1-a)D_a-8a-D_a^3=(3+a^2)(1-4a-a^4)\le0,
$$
impossible for $a<x$. Finally the denominator of the exponent is positive and strictly decreasing on $0<a<\sqrt2-1$, precisely the above-unity gain range under consideration. The numerator exceeds it by $\ln(2/(1-a))$, positive and increasing. The ratio is therefore strictly increasing, and equality is realized by §4.


## 6. Five finite witnesses and one boundary stress test

Use standard form $(a,b,c_+,c_-)$ with diagonal blocks $aI,bI$ and cross block $\operatorname{diag}(c_+,c_-)$. Cases A and B have parameters $(2.2,3.6,2.3,-2)$ and $(2,2.8,1.8,-1.5)$. For C, D, E take $(\tau,v,N)$ respectively $(0.5,0.225,0.8)$, $(0.6,0.32,1)$ and $(1,0.45,0.8)$, with
$$
 a=1+2N,\quad b=1+2(\tau N+v),\quad
 c_\pm=\pm2\sqrt{\tau N(N+1)} .
$$

For these five use stronger numerical choices instead of the guaranteed strategy: filters $\operatorname{diag}(1/r,1)$ and $\operatorname{diag}(1/s,1)$ after projection, then Pauli twirl. Digit 0 applies the recurrence as written; digit 2 first moves the last three weights $(B_1,B_2,B_3)$ to $(B_3,B_1,B_2)$ and then applies it. Read left to right, with no other error mixing, ending with hashing. The baseline is the proposal program [1] (rounded), not an optimized literature bound. The final column is a strict lower bound in ebits per input copy.

Case   $r$    $s$    Word     Baseline      Certified
----- ------ ------ -------- ------------- -------------
A      1.84   1.00   20       0.003453743   0.009252746
B      1.64   1.04   200      0.002405865   0.004400489
C      1.16   1.36   2000     0.001446906   0.002214307
D      1.20   1.28   2000     0.001052527   0.001363071
E      1.44   1.00   200      0.004458328   0.007290593


**Reproduction from the covariance.** Write $\Delta_\pm=(a+1)(b+1)-c_\pm^2$, $h=1/\Delta_++1/\Delta_-$. Direct inversion in §3 gives
$$
 \begin{aligned}
 p_0&=4/\sqrt{\Delta_+\Delta_-},& A&=1-(b+1)h,\quad B=1-(a+1)h,\\
 C&=c_+/\Delta_+-c_-/\Delta_-,& J&=c_+/\Delta_++c_-/\Delta_-.
 \end{aligned}
$$
Set $P=1+r^2s^2(AB+C^2+J^2)$, $Q=r^2 A+s^2 B$. The success probability is $p_0(P+Q)/(rs)^2$ and the weights are
$$
 (P+2rs C,\ Q-2rs J,\ Q+2rs J,\ P-2rs C)/(2(P+Q)).
$$
Multiply success by each $S/2$ and finally by $1+\sum_i q_i\log_2 q_i$ for the final weights $q_i$.

**Stress case.** At $(\tau,v,N)=(0.5,0.499,0.01)$ the raw projected $\Phi^+$ overlap is below 0.409. The projection benchmark in [1] returns zero. Applying (3) instead gives $d>0.00001920$ with $p>0.669$. Entry and 32 stationary rounds bring the excess above 0.822, giving rate $>1.07\cdot10^{-19}$ even counting only $1/3$ at the hashing stage. This tests positivity, not efficiency.

**Certification.** The accompanying check.py uses rational endpoints rounded out to multiples of $10^{-30}$ and integer square roots. In grouped quadratures $(q_A,q_B,p_A,p_B)$, the position block $Q_0$ is positive definite and the momentum block minus $Q_0^{-1}$ is positive definite by two principal minors; reflecting Bob makes the latter determinant negative. For logs, scale by powers of two into $[1,2]$; use the first 34 terms of $2\operatorname{atanh}u$, $u=(t-1)/(t+1)$, with remainder at most $2u^{69}/[69(1-u^2)]$. These checks certify the inequalities at the exact inputs, not at rounded JSON surrogates. Separate floating-point tests use the Fock series and four-qubit unitary in [1]; its candidate validator only checks bracket consistency, not achievability.

## Sources

1. Q. Qian, [proposal #3034, PC-90334](https://github.com/OpenRSI-Foundation/physics-commons/issues/3034), [verification program (fixed revision)](https://github.com/QingyunQian/OpenProblemHunter/blob/439520ec2ebf7bb07d8052cdbc7f79704f131855/proposals/two-mode-gaussian-distillable-entanglement/verify.py).
2. R. Simon, [Peres-Horodecki criterion in continuous variables](https://arxiv.org/abs/quant-ph/9909044), two-mode case.
3. G. Giedke, L.-M. Duan, J. I. Cirac and P. Zoller, [Distillability Criterion for All Bipartite Gaussian States](https://arxiv.org/abs/quant-ph/0104072).
4. D. Deutsch et al., [Quantum privacy amplification](https://arxiv.org/abs/quant-ph/9604039), Eq. (7).
5. I. Devetak and A. Winter, [Distillation of secret key and entanglement](https://arxiv.org/abs/quant-ph/0306078), Theorem 10.
6. F. A. Mele, L. Lami and V. Giovannetti, [Maximum tolerable excess noise in CV-QKD and improved lower bound on two-way capacities](https://arxiv.org/abs/2303.12867).
7. M. Barber and S. Pirandola, [Improved lower bound for the two-way-assisted quantum capacity of the bosonic thermal-loss channel](https://arxiv.org/abs/2609.27792), Bell permutations and protocol search.
8. S. Pirandola, M. Barber, L. Banchi and G. Spedalieri, [Two-way quantum and secret-key capacities of bosonic channels](https://arxiv.org/abs/2612.27191), reduction to state distillation.
9. M. Barber and S. Pirandola, [Heuristic Lookahead Distillation Protocol Search](https://arxiv.org/abs/2608.13644), qubit protocols.
