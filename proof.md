# The low-spin turn in a ferromagnetic ring

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Equal proposers of this submission. Literature question of Heson, Starr and Thornton [1]. Partial results for review.

## 1. The ordering question

Let $L\ge4$ be even. Take spin one half at each site of a cycle, with $\mathbf S_j$ the Pauli matrices divided by two acting on factor $j$ of $(\mathbb C^2)^{\otimes L}$. Set
$$
 h_{ij}=\tfrac14 I-\mathbf S_i\cdot\mathbf S_j
       =\tfrac12(I-P_{ij}),\qquad
 H=\sum_{j=0}^{L-1} h_{j,j+1}
$$
for distinct sites, where $P_{ij}$ exchanges factors and indices wrap modulo $L$. Thus a bond costs one on a singlet, zero on a triplet. Let $\mathbf J=\sum_j\mathbf S_j$ and
$$
 E_S=\min\operatorname{spec}\left(H\big|_{\mathbf J^2=S(S+1)}\right),
        \qquad S=0,1,\ldots,L/2 .
$$
These are **total spin** sectors, not sectors of fixed magnetization. The fully aligned multiplet has zero energy.

**Conjecture 2.1 of [1].** Is $E_0<E_1$ for every even $L>4$? At four sites there is equality. This would reverse the usual open-chain ordering at the lowest two spins.

This is a test of how closing a single bond changes ferromagnetic energy ordering. It is not a comparison of the two lowest eigenvalues in the unrestricted Hilbert space. The ordinary gap above the aligned ground space addresses a different end of the spin range.

\newpage

## 2. Results and separation of scales

Spitzer, Starr and Tran [2] studied short cycles. Heson, Starr and Thornton [1, Figure 1] give numerical results through $L=20$, prove singlet-sector simplicity in Lemma 2.3 and analyze single-mode trial states. Their conjecture is about all even lengths. The open-chain theorem does not apply to this periodic Hamiltonian.

**Finite result.** We certify $E_0<E_1$ for each even $6\le L\le20$ by integer Rayleigh tests and positive matrix bounds (§§13–17). The point is to certify the signs at these sizes, not to claim new numerical observations.

**Large rings.** We prove, uniformly in allowed total spin, the leading energy law predicted in the Bloch wall picture [3; 1, §3]:
$$
        L E_S=\frac{\pi^2}{2}\left(1-\frac{4S^2}{L^2}\right)+o(1).
$$
The error is absolute, not relative near full alignment. The argument does not identify exact Bethe eigenvectors. It uses path comparison, heat averaging of spin correlations and a projected spin helix.

For a normalized lowest singlet $\Theta$, put
$$
 Z_L=\left\|\sum_j e^{2\pi i j/L}S_j^+\Theta\right\|^2,
             \qquad S_j^+=S_j^x+iS_j^y .
$$
We get $Z_L/L^2\to1/12$ and
$$
                    E_1-E_0\le (8\pi^2+o(1))L^{-3}.
$$
The constant for $Z_L$ differs from the heuristic $1/8$ following Corollary 2.4 of [1]. The last inequality is an **upper** bound on the signed difference. Neither it nor equality of the leading energies proves the desired sign.

\newpage

## 3. Path comparison in the spin basis

For distinct sites $i,j,k$ and $a,b>0$ we have the operator inequality
$$
      a h_{ij}+b h_{jk}\ \succeq\
                   \frac{ab}{a+b}\, h_{ik}.
$$
Indeed, in the three-site sector with one down spin, the form of $h_{ij}$ is half the squared difference of the two coefficients at $i$ and $j$. Use weighted Cauchy–Schwarz on the path. The sector with one up spin follows by spin reversal. The two remaining sectors cost zero. This is the series case of moving-particle comparison [4].

Iterating, any simple path of $d$ bonds bounds the endpoint projector by $d$ times the sum of its bond projectors. No factor for a return journey is needed.

For a normalized spin-$S$ state of energy expectation $E$, average over starting positions, writing
$$
 C(r)=\frac1L\sum_j\langle\mathbf S_j\cdot\mathbf S_{j+r}\rangle .
$$
We have $C(0)=3/4$ and, for any integer $r$,
$$
 \frac14-\frac{E}{L}r^2\ \le\ C(r)\
           \le\ \frac14+\frac12{\bf1}_{r=0\bmod L}.
$$
Use the shortest path of length at most $|r|$ and average all translates. The exceptional diagonal value in the upper bound will matter.

The assumptions do not require a translation eigenstate. In particular $C$ is real, even and periodic by the average and commutation at distinct sites. The estimates are valid for arbitrary vectors of the specified total spin, not only energy minimizers.

\newpage

## 4. Averaging on two time scales

Write
$$
 c_k=\frac1L\sum_{r=0}^{L-1} C(r)e^{2\pi i kr/L},\qquad
 \lambda_k=1-\cos(2\pi k/L).
$$
Then $c_k=c_{L-k}\ge0$: multiplying by $L^2$ gives the sum over three components of the squared norms of the corresponding Fourier spin operators applied to the state. Also
$$
           \sum_{k=0}^{L-1} c_k=\tfrac34,\qquad
           c_0=\frac{S(S+1)}{L^2}.
$$

Let $X_t$ be a continuous-time symmetric nearest-neighbor walk on the integers, started at zero with total jump rate one. Its variance is $t$ and the characteristic function at $2\pi k/L$ is $e^{-t\lambda_k}$. Thus §3 gives
$$
 B(t)=\mathbb E C(X_t)=\sum_{k=0}^{L-1}c_k e^{-t\lambda_k},
$$
$$
       \frac14-\frac{E}{L}t\ \le\ B(t)\
       \le\ \frac14+O(L^{-1}+t^{-1/2}).
$$
For the upper bound the return probability modulo $L$ is $L^{-1}\sum_k e^{-t\lambda_k}$. Pair reflected indices and use $\lambda_k\ge8k^2/L^2$ up to $L/2$, then bound the Gaussian sum by an integral.

This removes the extra diagonal spin fluctuation without initially assuming where the nonuniform spectral weight sits. At $t=L^{4/3}$ the upper error is $O(L^{-2/3})$. At $T=L^{5/3}$ one can already distinguish the first frequency pair from every higher frequency on the larger scale $L^{-1/3}$.

\newpage

## 5. Energy cost and rigidity at the lower edge

Use the times of §4. Set $D=1/4-c_0$, $\delta=L^{-1/3}$ and
$$
             M=\sum_{k\notin\{0,1,L-1\}} c_k e^{-t\lambda_k}.
$$
Factoring out the first decay between $t$ and $T$ gives
$$
 B(T)-c_0\le u\left[B(t)-c_0-(1-v)M\right],
$$
where $u=e^{-(T-t)\lambda_1}$ and $v=e^{-(T-t)(\lambda_2-\lambda_1)}$. The two-time estimates imply
$$
          \frac{ET}{L}\ge (1-u)D+u(1-v)M-O(\delta^2).
$$
Use $1-u=2\pi^2\delta+O(\delta^2)$ and $1-v=6\pi^2\delta+O(\delta^2)$. Since $ET/L=\delta L E$ and $|D|,M$ are uniformly bounded, we obtain
$$
             LE\ge2\pi^2 D+6\pi^2 M-O(\delta).
$$
This gives the requisite uniform lower bound on dropping $M$ and replacing $S(S+1)$ by $S^2$ with a scaled error $O(L^{-1})$.

If $LE=2\pi^2D+o(1)$, we must have $M=o(1)$. Now $B(t)=1/4+O(\delta^2)$ from both sides, and $e^{-t\lambda_1}=1+O(\delta^2)$. Subtracting $c_0$ and $M$ shows
$$
                       c_1=c_{L-1}=D/2+o(1).
$$
In fact the error is $O(\delta)$ if the upper excess is $O(\delta)$. This concerns the first two Fourier coefficients, not concentration of the entire original mass $3/4$. Higher modes can still carry the diagonal fluctuation.

\newpage

## 6. Upper bound in the correct total spin sector

A twist with fixed magnetization need not have definite total spin. We project by adding auxiliary spins, without altering the ring Hamiltonian. First suppose that
$$
                 p=2S/L\le 1-\eta
$$
for a fixed $\eta>0$. For $j=0,\ldots,L-1$ let
$$
 n_j=(\sqrt{1-p^2}\cos(2\pi j/L),
       \sqrt{1-p^2}\sin(2\pi j/L),p)
$$
and take a normalized spinor in direction $n_j$ (Bloch vector $n_j$). Append $2S$ auxiliary spinors pointing down. Denote the full product by $\Phi$. The sum of its Bloch vectors is zero.

The auxiliary factor is in the symmetric spin-$S$ representation. Let $\Pi$ project onto the singlet of the entire enlarged system by averaging the simultaneous $\mathrm{SU}(2)$ rotations. By angular momentum addition, coupling auxiliary spin $S$ to a singlet forces the physical spin to be precisely $S$. Therefore, whenever the denominator is positive,
$$
         E_S\le\frac{\langle\Phi,H\Pi\Phi\rangle}
                        {\langle\Phi,\Pi\Phi\rangle},
$$
since $H$ acts only on the physical spins and commutes with $\Pi$. For $S=0$ no auxiliary spinors are needed.

The cost of one bond in the original product is
$$
       d_L=\frac{1-n_j\cdot n_{j+1}}4
           =\frac{(1-p^2)(1-\cos(2\pi/L))}{4}.
$$
To show that projection preserves this cost to leading order, it will suffice to compare two rotation integrals, one with and one without the spinors of the bond.

\newpage

## 7. Rotation integrals with two sites removed

Write a rotation as $U=aI+i b\cdot\sigma$, $a^2+|b|^2=1$, and use normalized Haar measure, uniform on this unit three-sphere. A single overlap in direction $n$ is
$$
                 z_n=a+i b\cdot n.
$$
Let $I_0$ be the integral of the product of all overlaps and $I_j'$ the corresponding integral omitting the two physical factors of bond $j,j+1$. Then
$$
             \langle\Phi,\Pi\Phi\rangle=I_0,\qquad
             \langle\Phi,H\Pi\Phi\rangle=d_L\sum_j I_j' .
$$
Indeed $h_{j,j+1}$ projects the two sites to a singlet, on which $U\otimes U$ is the identity.

Index all spinors by $i$ and define
$$
             A=\frac1L\sum_i (I_3-n_i n_i^T).
$$
The physical contribution is diagonal with entries $(1+p^2)/2,(1+p^2)/2,1-p^2$. Hence $c_\eta I_3\preceq A\preceq 2I_3$ for some $c_\eta>0$. Omitting two terms costs at most $2/L$ in this matrix.

For both products the identity $|z_n|^2=1-b^T(I_3-nn^T)b$ bounds their absolute value by $\exp(-c_\eta L |b|^2/4)$ for large $L$. Only neighborhoods of $a=\pm1$ matter. The two integrals over hemispheres agree for each product by antipodal symmetry: the number of spinors, with or without the bond, is even. This eliminates a potential cancellation between the two peaks.

\newpage

## 8. Uniform comparison of the peaks

On the positive hemisphere the density in $b$ is a constant times $(1-|b|^2)^{-1/2}$. Fix a small ball around zero. Outside it the contribution is exponentially small by §7 and integrability of the density. Use the branch of the logarithm vanishing at zero. Uniformly in unit $n$,
$$
 \log z_n=i b\cdot n-\tfrac12 b^T(I_3-nn^T)b+O(|b|^3).
$$
The linear terms sum to zero for the complete product; dropping two factors leaves a linear term bounded by $2|b|$.

Set $b=u/\sqrt L$. In the ball the logarithm of either product differs from $-u^TAu/2$ by at most
$$
          C\left(\frac{|u|+|u|^3}{\sqrt L}+\frac{|u|^2}{L}\right).
$$
The real parts of both exponents are bounded above by $-c_\eta |u|^2/4$. Interpolating linearly between exponents thus bounds the difference of exponentials by the displayed error times this Gaussian. The density correction in the ball is $O(|u|^2/L)$ after taking out the constant.

Integrating and extending the Gaussian to all space gives, for $I$ equal to $I_0$ or any $I_j'$,
$$
        I=C_* L^{-3/2}
          \left(\int_{\mathbb R^3}e^{-u^TAu/2}\,du
                     +O_\eta(L^{-1/2})\right)
$$
with the same positive $C_*$. The integral is bounded above and away from zero. This proves positivity of the projection norm for large $L$ and $I_j'/I_0=1+O_\eta(L^{-1/2})$ uniformly. Hence
$$
               L E_S\le \frac{\pi^2}{2}(1-p^2)+O_\eta(L^{-1/2}).
$$

\newpage

## 9. Near full alignment

For sequences with $p\to1$, let $n=L/2-S=o(L)$. The case $n=0$ is immediate. For $n\ge1$ use the normalized twisted vector on $n$ down spins with amplitudes
$$
                \binom Ln^{-1/2} \prod_{j\in D}\omega^j ,
           \qquad |D|=n,\quad \omega=e^{2\pi i/L}.
$$
Its $J^z$ eigenvalue is $S$. Each bond with opposite spins exchanges the two configurations with a phase ratio $\omega^{\pm1}$, so its total energy expectation is
$$
                  (1-\cos(2\pi/L))\frac{n(L-n)}{L-1}.
$$

After applying $J^+$, the coefficient on an $(n-1)$-set $B$ contains the factor $\sum_{j\notin B}\omega^j=-\sum_{j\in B}\omega^j$. For a uniform $k$-set the mean squared modulus of this latter sum is $k(L-k)/(L-1)$ by expanding pairs. Including the binomial normalization gives
$$
                       \|J^+\psi\|^2=\frac{n(n-1)}{L-1}.
$$
On magnetization $S$, $J^-J^+$ vanishes at spin $S$ and is at least $2S+2$ at higher spins. Hence the weight outside spin $S$ is $o(1)$. Positivity of $H$ shows that projecting and normalizing increases the energy by at most a factor $1/(1-o(1))$ as an upper estimate. In particular $L E_S\to0$.

Every sequence of spin fractions has a subsequence with a limiting fraction. The upper estimates here and in §8, with §5, prove the uniform absolute asymptotic in §2 by contradiction. No expansion at order $L^{-3}$ follows from the leading law.

\newpage

## 10. The singlet structure factor

For the lowest singlet use §§5 and 8 at $p=0$. We obtain
$$
         L E_0=\frac{\pi^2}{2}+O(L^{-1/3}),\qquad
         c_1=\frac18+O(L^{-1/3}).
$$
The first coefficient here is for **all three components** in the definition of $C$. A spin singlet is invariant under simultaneous rotations. In particular
$$
    \langle S_i^a S_j^b\rangle=
       \frac{\delta_{ab}}{3}\langle\mathbf S_i\cdot\mathbf S_j\rangle .
$$
This holds even for $i=j$ since the invariant second-rank tensor is a multiple of the identity. Put $X=\sum_j\omega^j S_j^z$. We have
$$
           \|X\Theta\|^2=L^2 c_1/3,\qquad
           Z_L=2L^2 c_1/3
                =L^2\left(\frac1{12}+O(L^{-1/3})\right).
$$
For the last equality use $S_j^+=S_j^x+iS_j^y$, not the full spin vector. This is the convention of [1, §2.2]. In particular the guess $Z_L\sim L^2/8$ in [1] would put more weight in the first two modes than the heat estimate permits.

The vector $X\Theta$ is a triplet whenever nonzero. Indeed $\mathbf J$ annihilates $\Theta$, so applying $\mathbf J^2$ to $X\Theta$ amounts to applying $\sum_a[J^a,[J^a,X]]$ to $\Theta$. The spin commutators give $2X$. We have proved nonvanishing for all sufficiently large even $L$.

\newpage

## 11. A one-sided estimate on the splitting

Take a real normalized lowest singlet, possible since the Hamiltonian and the spin Casimir are real in the magnetic basis. The energy forms of $X\Theta$ and $X^*\Theta$ agree by conjugation. Thus
$$
 2\langle X\Theta,(H-E_0)X\Theta\rangle
                  =\langle\Theta,[X^*,[H,X]]\Theta\rangle .
$$
For the bond $j,j+1$ the double commutator equals
$$
 \frac{|\omega^j-\omega^{j+1}|^2}{2}
          (S_j^+S_{j+1}^-+S_j^-S_{j+1}^+).
$$
The expectation of the parentheses is $4/3$ times the dot product expectation by isotropy. Summing and using §10 recovers the single-mode formula of [1, Corollary 2.4] for the trial excess:
$$
   \frac{\langle X\Theta,(H-E_0)X\Theta\rangle}{\|X\Theta\|^2}
          =\frac{8}{3}\,
             \frac{(L/4-E_0)\sin^2(\pi/L)}{Z_L}.
$$
Inserting our structure-factor limit gives
$$
       E_1-E_0\ \le\ \frac{8\pi^2}{L^3}
                         \left(1+O(L^{-1/3})\right).
$$

In the opposite direction, §§5 and 8 imply only $E_1-E_0\ge -O(L^{-4/3})$ by comparison of the two energies. These estimates leave even the sign unresolved asymptotically. In particular the positive double commutator is not evidence of a lower bound on every triplet: the vector tested here need not minimize in its sector.

\newpage

## 12. The four-site exception and the finite targets

For $L=4$ put $\mathbf A=\mathbf S_0+\mathbf S_2$ and $\mathbf B=\mathbf S_1+\mathbf S_3$. All bonds cross between these pairs, so
$$
     H=1-\mathbf A\cdot\mathbf B
       =1+\tfrac12(\mathbf A^2+\mathbf B^2-\mathbf J^2).
$$
Each pair has spin zero or one. At spin zero the minimum is one, from two zero-spin pairs. At spin one it is one, from a zero and a one. Thus $E_0=E_1=1$.

For larger even rings through twenty we prove $E_0<t<E_1$. The following table gives the rational comparison point $t$, the auxiliary shift $s$ used for the lower test, and the dimension of the complete computational subspace for that test before translation reduction.
$$
\begin{array}{r|rr|r}
 L&10^5t&10^5s&\tfrac12\binom{L}{L/2}\\\hline
 6&70000&71600&10\\
 8&54100&55200&35\\
 10&44200&44900&126\\
 12&37400&37900&462\\
 14&32440&32780&1716\\
 16&28640&28880&6435\\
 18&25650&25820&24310\\
 20&23220&23360&92378
\end{array}
$$
The shift need not itself be a certified lower bound. It leaves room to verify a positive factorization with an explicit residual. The proof is a reproducible computation; details follow so the tests can also be implemented independently.

\newpage

## 13. Magnetic words and two penalties

Work in the $J^z=0$ basis of bit words with $L/2$ down spins. Every integer spin multiplet has a magnetic-zero member. In this basis
$$
    \mathbf J^2=J^-J^+=\tfrac L2 I+
        \text{adjacency for exchanging any unlike pair}.
$$
In fact each down spin can be raised and then lowered at its original site or at any originally up site. A bond of $2H$ on an unlike pair adds one on the diagonal and minus one at the exchanged word. Equal pairs contribute zero.

**Singlet upper test.** Use $H+\mathbf J^2$. Every positive spin costs at least two. A Rayleigh quotient below $t<1$ therefore proves $E_0<t$, even if the proposed vector is not itself a singlet.

**Triplet lower test.** Restrict to odd spin, and use
$$
             K=H+\tfrac18(\mathbf J^2-2 I).
$$
It agrees with $H$ on all triplets. Positivity of $K-tI$ on the whole odd-spin subspace suffices. The penalty pushes all odd spins three or higher to at least $10/8$ since $H\succeq0$.

Let $F$ complement all bits. Rotation by $\pi$ about the $x$ axis on the full tensor space equals $(-i)^L F$. Within a spin-$S$ multiplet the rotation acts on its magnetic-zero vector by $(-1)^S$, as seen by realizing spin $S$ on the symmetric power of $2S$ spinors. Thus
$$
                      F=(-1)^{L/2-S}
$$
on this line. Complementation has no fixed words, so either parity has exactly half the central binomial dimension. This reduction does not assume any minimizing momentum for $E_1$.

\newpage

## 14. Orbit reduction including short periods

Let $T$ be one cyclic shift of a word. For each orbit under $T,F$ use a representative $x_i$, orbit size $d_i$ and full stabilizer. Label the other words as $T^a F^b x_i$. For momentum $k$ and complement parity $(-1)^f$ put
$$
               \chi(a,b)=e^{2\pi i ka/L}(-1)^{fb}.
$$
Take vectors whose amplitudes change by $\chi$ on each orbit. The orbit contributes one coordinate if its stabilizer lies in the kernel of $\chi$, none otherwise. This follows by transporting the amplitude at $x_i$; in particular it handles simultaneous shorter shifts and flips. The direct sum of these spaces exhausts the desired parity by finite Fourier decomposition.

For a real symmetric matrix $M$ commuting with both permutations, its reduced entries on the retained representatives in normalized coordinates are
$$
       \sqrt{d_i/d_j}\sum_{y\in\mathrm{orb}(x_j)}
                        M_{x_i,y}\,\chi(a_y,b_y).
$$
Indeed a vector with coordinate $u_j$ takes value $\chi(a_y,b_y)u_j/\sqrt{d_j}$ at $y$. Evaluate $M$ on the representative row and multiply by $\sqrt{d_i}$. Conjugate momenta have conjugate matrices and equal spectra. For the lower test use every $k=0,\ldots,L/2$, checking the total dimension with interior momenta counted twice.

For the singlet upper test use $k=L/2$ and $f=L/2\bmod2$. All phases are signs. It suffices to succeed at this one momentum. No statement about the exact lowest singlet's symmetry is needed for validity of a successful test.

\newpage

## 15. Integer upper and lower tests

For the upper test the code uses integer amplitudes $w_i$ at the representatives, transported by signs. Its exact quotient is
$$
   \frac{\sum_i d_i w_i\sum_{y} [2(H+\mathbf J^2)]_{x_i,y}
                      \chi(a_y,b_y) w_{j(y)}}
        {2\sum_i d_i w_i^2},
$$
with excluded orbits omitted. A sparse eigensolver suggests the integers. The code verifies the nonzero denominator and comparison with $t$ by integer operations.

For a lower block of dimension $n$, let $Q=2^{24}$ and $D=Q^2$. Generate a triangular complex factor $C$ with integer real and imaginary parts by rounding a suggested Cholesky factor at scale $Q$. The proof only needs the residual of $CC^*$ against $D(K-sI)$.

Enclose the lower triangle of $D(K-sI)$ as follows. For $8K$ use four times the template of $2H$ plus the template of $\mathbf J^2$, then account for the scalar $-2$ separately. Each non-scalar contribution uses an integer coefficient of absolute value at most 100 times
$$
             \tfrac D8\sqrt{d_i/d_j}\,e^{2\pi i ka/L},
$$
with the flip sign absorbed in the coefficient. There are at most $1+L^2/4\le101$ contributions per representative row. Arb at 160 bits checks an integer approximation with error below two in **each** real component before multiplying by the coefficient. Subtract $D/4+\lfloor Ds\rfloor$ on the diagonal.

Call the lower-triangle array $A+iB$. Its error in the sum of absolute real and imaginary parts is at most $401\cdot101$ per entry, including diagonal rounding. Only the lower triangle is used to verify the target Hermitian matrix.

\newpage

## 16. Bounding the integer residual

For $j\le i$ compute
$$
 R_{ij}=|A_{ij}-\Re(CC^*)_{ij}|+|B_{ij}-\Im(CC^*)_{ij}|.
$$
Reflect this **bound** to the other triangle. Let $e$ be the largest row sum. The true residual is Hermitian; its operator norm divided by $D$ is bounded by
$$
                     \Delta=(e+401\cdot101 n)/D
$$
by the row-sum estimate. Since $CC^*$ is positive semidefinite, $K\succeq(s-\Delta)I$ on the block. The code checks $\Delta<s-t$ with integers. It need not establish the conditioning, accuracy or invertibility of the floating factorization.

**Range checks.** A scaled rounding table entry has magnitude at most $D$ in each component, checked before matrix assembly. Even $101\cdot100D$ plus the diagonal shift fits in signed 64 bits. The assembled entries are checked against $2^{54}$. The integer upper-test weights and quotients use Python integers for the final sums and products; small template entries and orbit sizes fit in their fixed types.

The C++ calculation first checks triangularity, that the absolute components are at most $2^{28}$, and that each row of $C$ has squared norm at most $2^{54}$. The squared norm is checked at each addition. By Cauchy–Schwarz the sum of absolute products for either real or imaginary component of a Gram entry is at most $2^{54}$, safe in any reduction order. The sum of the two absolute residual components is then at most $2^{56}$. Row sums are checked at each addition against $2^{55}$. The dimension cap 6000 also keeps integer indexing safe.

Thus the floating arithmetic in the search is not used as a certificate of the sign. The remaining transcendental evaluations used for the lower test are the explicitly enclosed phases and square roots.

\newpage

## 17. Reproduction and cross-checks

The attached guide gives the build and run commands. The program reconstructs witnesses and checks them immediately. In the recorded run the following are conservative decimal bounds, each rounded outward using the reported integers. The inequalities for $t$ in §12 are the main comparison; individual reconstructed witnesses may differ slightly.
$$
\begin{array}{r|r|rr}
 L&\text{blocks tested}&E_0\text{ below}&E_1\text{ above}\\\hline
 6&4&0.69723&0.71599\\
 8&5&0.53950&0.55199\\
 10&6&0.44109&0.44899\\
 12&7&0.37343&0.37899\\
 14&8&0.32394&0.32779\\
 16&9&0.28611&0.28877\\
 18&10&0.25623&0.25810\\
 20&11&0.23203&0.23325
\end{array}
$$
At $L=20$ the largest tested lower block has dimension 4639. Conjugation accounts for the remaining momenta. The independent dimension check in §14 includes all short-period orbits.

For even $4\le L\le16$ we also directly assembled magnetic-zero and magnetic-one sectors without translation or complement reduction. We used local singlet overlaps to form $H$ and a separate total raising matrix to penalize higher spins. This numerical check reproduced the ordering and the double-commutator normalization. For instance at $L=16$ we obtained $Z_L/L^2\simeq0.12012067$ and trial excess $0.01225779$.

Negative controls at length six reject a comparison point below the lowest singlet, an excessive shift above the lowest triplet and a damaged factor. Only the integer and enclosure test, not agreement of numerical eigenvalues, is used for the finite inequalities.

\newpage

## 18. Sources and open step

[1] D. Heson, S. Starr and J. Thornton, [Violation of Ferromagnetic Ordering of Energy Levels in Spin Rings for the Singlet](https://arxiv.org/abs/2307.12773v5), 7 January 2025, [journal record](https://doi.org/10.1088/1742-5468/adaae2). Numbering refers to v5. See (1)–(2), Figure 1, Conjecture 2.1 on p. 3, Lemma 2.3, Corollary 2.4 and the discussion of $Z_L$ and the single-mode estimate, and §3 for the leading-law prediction.

[2] W. Spitzer, S. Starr and L. Tran, [Counterexamples to Ferromagnetic Ordering of Energy Levels](https://arxiv.org/abs/1107.1266v2), [J. Math. Phys. 53, 043302 (2012)](https://doi.org/10.1063/1.3699015). Earlier short-ring results and discussion of numerical evidence.

[3] A. Dhar and B. S. Shastry, [Bloch Walls and Macroscopic String States in Bethe's Solution of the Heisenberg Ferromagnetic Linear Chain](https://arxiv.org/abs/cond-mat/0005397v1), [Phys. Rev. Lett. 85, 2813 (2000)](https://doi.org/10.1103/PhysRevLett.85.2813). Compare the twisted spin vectors on p. 3. We use the Hamiltonian normalization of [1].

[4] J. P. Chen, [The moving particle lemma for the exclusion process on a weighted graph](https://arxiv.org/abs/1606.01577v4), Theorem 1. We prove the path case directly in §3.

[5] R. Ferydouni and B. Nachtergaele, [On the Spectrum of Some Temperley–Lieb Spin Chains](https://arxiv.org/abs/2609.38074v1), September 2026. See §3.2, (3.7) for the open sum and the discussion following Proposition 2.2 for the periodic distinction.

We have not located a proof or disproof for all even lengths. The unresolved comparison requires controlling the entire triplet sector relative to the singlet minimum. The partial results here are submitted for review.
