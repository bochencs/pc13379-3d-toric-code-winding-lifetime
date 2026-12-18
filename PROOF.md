# Three winding bits in the cubic toric code with two noncommuting fields

## Result and conventions

Put a qubit on each edge of the periodic cubic complex of side \(L\). Write
\[
 H_0=-\sum_v A_v-\sum_p B_p,\quad
 V=\sum_e(h_xX_e+h_zZ_e),\qquad H=H_0-V ,
\]
where the star \(A_v\) multiplies the incident \(X\)'s and \(B_p\) multiplies the boundary \(Z\)'s. Let \(\rho=e^{-\beta H}/\operatorname{Tr}e^{-\beta H}\).
Here is one sufficient parameter range, chosen for simple estimates. Set \(D=64\) and \(h=\max(h_x,h_z)\).

**Theorem.** Fix any finite \(\beta=1/T\ge 5\) and any two positive fields satisfying
\[
 \lambda:=D^2 2^D\left(\exp(2\beta h e^{12\beta})-1\right)\le 10^{-12}. \tag{1}
\]
Use the thermal dynamics specified below. There are eight density matrices \(\sigma_b\) and one projective readout \(P_b\), indexed by \(b\in\mathbb F_2^3\), with
\[
 \max_b\left(1-\operatorname{Tr}P_b e^{t\mathcal L}(\sigma_b)\right)
 \le C t e^{-cL} \qquad(t\ge 0) . \tag{2}
\]
Here and below \(c,C>0\) may change between estimates and depend on the fixed parameters, independently of \(L\). Estimates are for sufficiently large \(L\). Thus the lifetime below any fixed small positive error threshold grows at least exponentially. The readout returns the three usual winding parities on the field-free code space.

The encoding is a thermal one, \(\sigma_b=P_b\rho P_b/\operatorname{Tr}(P_b\rho)\). Every denominator tends to \(1/8\). One may prepare by measuring the decoded label on fresh equilibrium samples and retaining the requested outcome. No operation or measurement occurs during storage. The fields have a positive upper bound for each fixed low temperature, with no system size dependence. This proof gives no temperature-independent field window as \(T\) tends to zero.

**Bath model.** We specify an effective Markovian bath with one channel per edge and spin \(S=X_e,Z_e\), all with the same fixed rate \(\gamma>0\). Set \(a=\beta/4\), \(\operatorname{ad}_H A=[H,A]\), and
\[
 J_S=e^{-aH} S e^{aH},\qquad M_S=J_S^\dagger J_S,\qquad
 K_S=\tfrac i2 \tanh(a\operatorname{ad}_H)(M_S).
\]
Functions of the commutator multiply the \(ij\) matrix element in an energy basis by the function evaluated at \(E_i-E_j\). Define
\[
 \mathcal L(\omega)=-i[H,\omega]
 +\gamma\sum_S \left(-i[K_S,\omega]+J_S\omega J_S^\dagger
                 -\tfrac12\{M_S,\omega\}\right). \tag{3}
\]
Locality here means exponentially decaying spatial tails in operator norm about each edge, uniformly in volume, with bounded norm per channel. The bath part obeys Kubo–Martin–Schwinger detailed balance. We prove both statements and relaxation to the unique equilibrium below. This choice specifies frequency filtering and coherent bath corrections at the generator level. A fully secular weak-coupling limit is a distinct dynamics, for which we make no claim.

The central step is a comparison of **diagonal blocks at fixed star and plaquette syndrome**. Even a distant pair of star defects has constant energy. We never need to erase those defects. We compare magnetic contours with exactly the same star signs on both sides.

## 1. Geometry, labels and the readout

Use binary chains and cochains with addition modulo two. Write \(z\) for an edge configuration in the \(Z\) basis, with sign \((-1)^{z_e}\). Write \(d\) for coboundary and \(\partial\) for boundary. A primal edge cochain is also a dual plaquette chain, and \(dz\) corresponds to its dual boundary. Indeed a primal plaquette contains an edge exactly when the corresponding dual edge bounds the corresponding dual plaquette. We use periodic coordinate distance (maximum of the three circular distances) on cell centers, and include vertices of cells when specifying containing boxes.

We recall three elementary facts with their proofs.

* A flat edge configuration \(x\) (\(dx=0\)) is determined modulo a vertex gradient by its sums along three coordinate loops. Lifting to the infinite lattice, define a potential by integration along paths from the origin. Adjacent steps in distinct axes can be swapped across a square, and a step and its inverse cancel. Sorting steps by axis proves path independence. The potential changes by a constant under each period translation because its gradient is periodic. These three constants are the loop sums and must vanish for the potential to descend. All triples occur by putting ones on edges crossing selected coordinate seams.
* A closed primal or dual edge chain in a lifted rectangular box bounds plaquettes in that box. Decompose its even graph into closed walks by following unused edges until returning, and repeat. Sorting and cancelling the steps of each walk as above expresses it as the boundary of the swept squares. Sorting preserves the box since each coordinate follows its original sequence of steps.
* A flat cochain supported in a small box is a product of star flips, in additive notation a gradient, with potential supported inside the box enlarged by one layer. Each coordinate loop can be translated off the box, so all periods vanish by the first fact. Outside the enlargement the potential is constant since the complement is connected. Indeed one can keep one coordinate outside its interval while moving the other two to fixed exterior coordinates, then move the first. Subtract the constant. Here small boxes have each side shorter than half the period.

The plaquette signs are specified by a dual boundary \(f=dz\), and the star signs by a set \(u\) of vertices carrying minus signs. The star group translates \(z\) by gradients, with only the relation that the product of all stars is identity, since a function of zero gradient is constant. Thus \(u\) must have even cardinality. For each \(f\), the configurations form eight gradient orbits by the first fact. On each orbit translation acts regularly, hence each even \(u\) gives a one-dimensional simultaneous eigenspace there. Explicitly, sum the translated basis vectors with the signs of the character prescribed by \(u\). The signs are consistent by even parity, and translation determines all coefficients from one. The joint syndrome \(s=(u,f)\) therefore has a space of dimension eight, with projection \(R_s\), and unperturbed energy
\[
 E_s=-\#\{v\}-\#\{p\}+2|u|+2|f|.
\]

Set \(r=\lfloor L/1024\rfloor\) and take \(r\ge 10\). Components of a dual edge set are connected by shared vertices. For each connected even component of vertex diameter at most \(8r\), choose a deterministic filling by dual plaquettes in the box of radius \(8r\) about a deterministically selected vertex of that component. The box lifts without a seam ambiguity because its width is less than half the period. If all components of \(f\) meet the cutoff, let \(F(f)\) be the sum of their fillings. Otherwise choose any deterministic filling of \(f\) as a whole, which exists by admissibility. Interpret the filling as a primal cochain. The readout computes the loop sums of the flat cochain \(z+F(f)\), for instance by measuring the edges in the \(Z\) basis and processing classically. The associated projectors \(P_b\) are constant on each gradient orbit, commute with \(R_s\), and have rank one on each \(R_s\). The empty filling gives the stated code-space convention.

Let \(G\) project on syndromes with every component of \(f\) having fewer than \(r\) edges. For any operator \(O\) supported on edges with centers in a ball of radius \(r\),
\[
 [O,P_b]G=0 . \tag{4}
\]
It suffices to consider a Pauli word on a good configuration. Its bit flips form a cochain \(x\) and change \(f\) to \(f'=f+dx\). The vertices touching \(dx\) lie within radius \(r+2\). Old components meeting those vertices lie within \(2r+2\), and every newly formed or modified component is contained in that same box. All other components retain their chosen fillings. The changed components have diameter at most \(4r+4\le8r\), so the local filling rule applies at **both** ends, even when the output has many edges. Thus \(x+F(f)+F(f')\) is flat and supported within radius \(11r+4\). It has zero periods by the third fact. Phases do not affect the label, proving (4).

## 2. Comparison of Gibbs blocks

Join distinct primal edges if they belong to a common star or plaquette. A closed neighborhood has size at most \(D\) by counting two stars and four plaquettes at an edge. For a set \(A\) of edges write \(N[A]\) for its closed neighborhood. A polymer is a nonempty connected edge set in this graph. Polymers are compatible when disjoint and nonadjacent. There are at most \(D^{2m}\) polymers of size \(m\) containing a specified edge, since traversing a spanning tree out and back gives a walk of length \(2m-2\) that records the set.

Consider the operator on the syndrome space
\[
 W_s=e^{\beta E_s}R_s e^{-\beta H} R_s\big|_{\operatorname{ran}R_s}.
\]
Expansion in insertions of \(V\) gives a gas of compatible polymers,
\[
 W_s=\sum_{\mathcal A\ {\rm compatible}}\ \prod_{A\in\mathcal A} w_s(A),
 \qquad \|w_s(A)\|\le q^{|A|},\qquad q=e^{2\beta h e^{12\beta}}-1 . \tag{5}
\]
Here the empty product denotes the identity. We give the expansion in detail because noncommutativity and the global logical degrees of freedom matter.

The solution \(U(t)=e^{tH_0}e^{-tH}\) satisfies \(U'=V(t)U\), \(V(t)=e^{tH_0}V e^{-tH_0}\). Iterating the integral equation gives ordered products of insertions at times in \([0,\beta]\), latest on the left. At finite volume this series converges absolutely by the exponential series. Each insertion of a specified spin is its coefficient times that spin dressed only by the incident checks, since all checks commute. It has norm at most \(h e^{12\beta}\) by conjugation with at most six unit-norm checks. Its syndrome flip pattern equals that of the bare spin. A word survives projection only if it returns every check sign.

Group the distinct edges used into connected components. Different components have disjoint sets of incident checks. Dressed insertions from different components commute because bare spins on them commute, as do all checks, and no incident check of one touches a bare spin of another. Return of every sign thus holds separately on each component, and each returning subword preserves the syndrome space. Define \(w_s(A)\) to sum the integrated returning words using exactly the edges of \(A\), restricted to that space. All interleavings of component time orders partition the product of their time simplices up to null boundaries. This proves the factorization without tracing out the logical space. For positive counts \(n_e\) on \(A\), the integrated norm sum is bounded by
\(\prod_{e\in A}(2\beta h e^{12\beta})^{n_e}/n_e!\)
by the multinomial count. Summing proves (5).

For \(m=|A|<r\), \(w_s(A)\) is a real scalar times identity. Its scalar depends only on the check signs in a box of radius \(10m\) about any chosen edge of \(A\). Indeed, along a word the conjugations contribute real scalar factors determined by the intermediate signs of incident checks, since the bare spins flip prescribed signs. The net bare word is, up to sign, \(X(x)Z(y)\). Return means \(dx=0\) and \(\partial y=0\). The support lifts into a box of radius \(2m+2\) about the chosen edge by connectedness. The geometric facts above express \(X(x)\) as a product of nearby stars and \(Z(y)\) as a product of nearby plaquettes, all within the stated larger box. This also shows why large polymers must still be treated as matrices.

Let \(Z_s(U)\) be the scalar partition sum over compatible small polymers (\(|A|<r\)) contained in an arbitrary subset \(U\) of edges. We also use such sums with scalar activities interpolated linearly between two syndromes. The bounds in (5) are preserved. For \(e\in U\), splitting on the polymer containing \(e\) gives
\[
 Z(U)=Z(U\setminus\{e\})+
 \sum_{A\ni e,\ A\subset U} w(A)Z(U\setminus N[A]).
\]
Inductively \(Z(U)>0\) and \(1/2\le Z(U)/Z(U\setminus\{e\})\le3/2\). The starting partition sum \(Z(\varnothing)\) equals one. For the induction step divide by \(Z(U\setminus\{e\})\) and successively delete at most \(Dm\) further edges in each summand, using the lower ratio for smaller sets. The absolute deviation from one is at most \(\sum_{m\ge1}\lambda^m<1/2\). In particular deleting \(k\) edges increases the partition sum by at most a factor \(2^k\).

Write \(Z_s\) for the small-polymer sum on all edges. Suppose \(s,s'\) differ precisely on a set \(B\) of check signs. Differentiating the logarithm of the interpolated partition sum, each activity derivative is multiplied by \(Z(U\setminus N[A])/Z(U)\le 2^{Dm}\). The derivative vanishes unless a changed check is within \(10m\) of a root edge. For each such check at most \(10^6 m^3\) possible root edges occur by cubic volume counting. Thus
\[
 |\log Z_s-\log Z_{s'}|
 \le |B|\,2\cdot10^6\sum_{m\ge1}m^3\lambda^m \le |B| . \tag{6}
\]
For the last estimate \(m^3\le 8^{m-1}\) by induction.

In (5) fix the family of large polymers and sum the small ones on the complement of the large closed neighborhoods. By the deletion estimate, a large polymer of size \(m\) then costs at most \(2^{Dm}q^m\) relative to \(Z_s\). Dropping compatibility in the norm bound, summing over all nonempty families, and using \(1+x\le e^x\), we get
\[
 \|W_s/Z_s-I\|\le
 \exp\left(3L^3\sum_{m\ge r}\lambda^m\right)-1
 =:\eta_L\le C e^{-cL}. \tag{7}
\]
This comparison is uniform over syndromes, including those with arbitrarily many star defects. Since \(W_s\) is positive Hermitian, its expectation on any unit vector lies between \((1\pm\eta_L)Z_s\), meaning the two bounds with the respective signs. Each readout has rank one on every syndrome. Taking the traces in the numerator and denominator of its probability therefore gives
\[
 \frac{1-\eta_L}{8(1+\eta_L)}
 \le p_b:=\operatorname{Tr}P_b\rho
 \le \frac{1+\eta_L}{8(1-\eta_L)}. \tag{8}
\]

## 3. Magnetic contours

For a bad \(f\) remove **all** components with at least \(r\) edges, with union \(B\) of size \(k\). Every remaining component bounds in a box. Hence \(f'=f\setminus B\) is admissible regardless of the individual homology of the removed components. Keep \(u\) fixed. The unnormalized Gibbs weight of \(s=(u,f)\) is \(e^{-\beta E_s}\operatorname{Tr}W_s\). By (6) and (7) its ratio to the weight for \(s'=(u,f')\) is bounded by
\[
 \frac{1+\eta_L}{1-\eta_L}e^{-(2\beta-1)k}\le 2e^{-(2\beta-1)k}.
\]
For each fixed removed family, the map to \(s'\) is injective. There are at most \(3L^3\, 12^{2m}\) connected dual edge sets of size \(m\) by the same walk count, since the closed edge neighborhood for vertex adjacency has size at most eleven. Summing over nonempty families as in (7) gives
\[
 \epsilon_L:=\operatorname{Tr}(I-G)\rho
 \le 2\left[\exp\left(3L^3 \sum_{m\ge r}
             (144 e^{1-2\beta})^m\right)-1\right]\le C e^{-cL}. \tag{9}
\]
Indeed \(144 e^{-9}<1\). This is the only low-temperature contour estimate needed.

## 4. Thermal character and locality of (3)

For clarity, all norm estimates without a subscript use operator norm. We first verify the bath algebra, then spatial decay.

Write \(s_i=\sqrt{\rho_{ii}}>0\) in the energy basis, and suppress \(S\). The drift \(K\) is Hermitian by oddness and
\[
 J\sqrt\rho=\sqrt\rho J^\dagger,\qquad
 K_{ij}=-\frac i2\frac{s_i-s_j}{s_i+s_j}M_{ij}.
\]
Consequently for \(B=-M/2-iK\), \(B_{ij}=-s_i M_{ij}/(s_i+s_j)\), so \(B\sqrt\rho=\sqrt\rho B^\dagger\). The bath channel generator is
\(F(\omega)=J\omega J^\dagger+B\omega+\omega B^\dagger\).
The identities give \(F(\sqrt\rho A\sqrt\rho)=\sqrt\rho F^*(A)\sqrt\rho\), where \(F^*\) is the trace adjoint. This is detailed balance for the inner product \(\operatorname{Tr}(\sqrt\rho A^\dagger\sqrt\rho C)\) on observables. In particular \(F(\rho)=0\) since \(F^*(I)=0\). The Hamiltonian part preserves \(\rho\) too.

For finite volume the exponential of (3) is completely positive and trace preserving. Indeed split off the sum of jump maps, whose exponential is completely positive by its power series. The other generator has the form \(A\omega+\omega A^\dagger\), with exponential conjugation by \(e^{tA}\). Alternating these two exponentials over \(n\) steps of length \(t/n\) converges to the full exponential by a Taylor error of order \(n^{-2}\) per step and bounded products at fixed \(t,L\). Trace preservation follows by differentiating. Positivity and trace preservation imply trace-norm contraction on Hermitian inputs by splitting into positive and negative parts.

For any eigenobservable \(\mathcal L^*(Y)=i\nu Y\), \(\nu\) real, expand directly
\[
 \mathcal L^*(Y^\dagger Y)-\mathcal L^*(Y^\dagger)Y
 -Y^\dagger\mathcal L^*(Y)=\gamma\sum_S[J_S,Y]^\dagger[J_S,Y].
\]
Tracing against \(\rho\) makes the left side zero. Full rank implies each commutator vanishes, so \(e^{aH}Ye^{-aH}\) commutes with all single-edge \(X,Z\), which generate the matrix algebra. Hence \(Y\) is scalar. The semigroup is bounded (split arbitrary matrices into Hermitian parts), excluding growing eigenmodes and Jordan blocks on the imaginary axis. This proves convergence to the unique equilibrium. No exact conserved sector is used.

### Imaginary-time conjugation

For \(0\le t\le a\), let \(Y(t)=e^{-tH}e^{tH_0}\), so \(Y'=Y V_t\), \(V_t=e^{-tH_0}V e^{tH_0}\). For any fixed \(A\), \(Y(t)AY(t)^{-1}\) has derivative \(Y(t)[V_t,A]Y(t)^{-1}\). Use the iterated integral series for this identity with \(A=e^{-aH_0}S e^{aH_0}\), and evaluate at \(a\). Its sum is \(J_S\). The seed has norm at most \(e^{12\beta}\) and support in the closed neighborhood of its edge. Each summand of \(V_t\) has norm at most \(h e^{12\beta}\) and support in the closed neighborhood of its own edge. At the \(j\)-th nested commutator the accumulated support contains at most \(jD\) edges, so at most \(2D^2 j\) summands can meet it. Thus total order-\(n\) norm is bounded by
\[
 e^{12\beta}(4D^2\beta h e^{12\beta})^n .
\]
The simplex volume supplies the cancelling factorial. The base is bounded by \(2\lambda/2^D<1/2\) by \(e^x-1\ge x\) for \(x\ge0\) and (1). The terms have support within radius \(4(n+1)\) by the overlapping neighborhoods. Truncation gives bounded approximants to \(J_S\) on balls of radius \(R\) with errors \(C e^{-cR}\), and multiplying approximants gives the same for \(M_S\). Moreover \(\|[H,M_S]\|\le C\), by telescoping successive integer-radius approximants. Each difference costs at most \(C e^{-cR}\) and meets at most \(C(R+1)^3\) bounded local Hamiltonian terms.

### Real-time localization

Put \(\tau_t(A)=e^{itH}A e^{-itH}\). The following elementary propagation bound suffices. For a norm-one single-edge operator \(B\) at \(y\), let \(C_y(U,t)\) be the supremum of \(\|[\tau_t(A),B]\|\) over norm-one operators on \(U\). Write \(H=\sum_Z H_Z\) using the original local terms, of bounded support size and norm with a bounded number through any edge. For \(t\ge0\),
\[
 C_y(U,t)\le 2{\bf 1}_{y\in U}
 +2\sum_{Z\cap U\ne\varnothing}\|H_Z\|\int_0^t C_y(Z,s)\,ds .
\]
Indeed the derivative of the commutator is a norm-preserving homogeneous commutator evolution generated by \(\tau_t(\sum_{Z\cap U\ne\varnothing} H_Z)\) plus source terms bounded by the displayed integrand, by the Jacobi identity. Integrating after unitary conjugation gives the bound. The same estimate holds for negative times with reversed evolution. Iteration produces chains of intersecting supports from \(U\) to \(y\). The number at length \(n\ge1\) is bounded by \(|U|C^n\), all term norms are bounded, and each step advances at most two units of distance. The remainder tends to zero by the factorial denominator and \(C_y\le2\). Weighting each reaching chain by the upper bound \(e^{2n-d(y,U)}\) for its indicator gives
\[
 C_y(U,t)\le C|U|\exp(v|t|-d(y,U))
\]
for a fixed \(v>0\).

Let \(\Pi_R\) be the contraction averaging over independent Pauli conjugations outside the radius-\(R\) ball about \(S\). It retains only operators supported inside the ball, as seen by expanding in Paulis. Replace \(M=M_S\) by its radius-\(R/2\) approximant and telescope the outside averages. Each single-site averaging error is bounded by the maximum commutator with a Pauli there. Summing the preceding bound over exterior edges costs only a polynomial in \(R+1\) times \(e^{v|t|-R/2}\) because the number of edges up to distance \(n\) is at most \(C(n+1)^3\). Including the replacement error gives
\[
 \|(I-\Pi_R)\tau_{\pm t}(M)\|\le C e^{-cR}
 \quad(0\le t\le bR)
\]
for some \(b>0\), for example \(b=1/(4v)\).

Put \(\kappa=\pi/(2a)\). In the energy basis,
\[
 K_S=\frac{\kappa}{2\pi}\int_{t>0}
        \frac{\tau_t(M)-\tau_{-t}(M)}{\sinh(\kappa t)}\,dt . \tag{10}
\]
For the scalar identity, integrate \(e^{iwz}/\sinh z\), \(w\) real, around the strip between imaginary parts \(0,\pi\), oriented counterclockwise and indented inward at both poles. The vertical ends vanish as their real parts tend to opposite infinities. If \(I\) denotes the principal value on the real line, the two straight contributions total \((1+e^{-\pi w})I\). The clockwise semicircles contribute \(-i\pi+i\pi e^{-\pi w}\), from residues \(1,-e^{-\pi w}\). There are no interior poles. Thus \(I=i\pi\tanh(\pi w/2)\). Pairing positive and negative variables and rescaling gives (10).

For \(0<t<e^{-R}\), the difference in (10) has norm at most \(2t\|[H,M]\|\), so that part costs \(C e^{-R}\) even after applying \(I-\Pi_R\). From \(e^{-R}\) to \(bR\) the preceding propagation estimate and the integral of \(1/\sinh(\kappa t)\) give an error at most \(C(1+R)e^{-cR}\). Beyond \(bR\) the kernel itself has exponential tail and \(\|M\|\le C\). These estimates also bound \(\|K_S\|\) uniformly, by using the linear-in-time bound up to time one and boundedness thereafter. This proves the required exponential locality of all operators in (3).

## 5. From a rare contour to a worst-case lifetime

Fix a label, put \(P=P_b\), and use \(\|\cdot\|_1\) for trace norm. For \(O\) equal to any individual term of \(H\), any \(J_S,M_S,K_S\), or their adjoints, (4) and the radius-\(r\) approximants give
\[
 \|[O,P]\rho\|_1
 \le C e^{-cr}+2\|O\|\|(I-G)\rho\|_1
 \le C e^{-cr}+2\|O\|\sqrt{\epsilon_L}.
 \tag{11}
\]
The last inequality follows by writing \((I-G)\rho=(I-G)\sqrt\rho\,\sqrt\rho\) and applying Hilbert–Schmidt Cauchy–Schwarz in the trace-norm dual pairing. Taking adjoints also bounds \(\|\rho[O,P]\|_1\). The argument needs no joint diagonality of \(\rho\) and the readout.

Subtract \(P\mathcal L(\rho)P=0\) from \(\mathcal L(P\rho P)\). For left and right multiplication the differences are respectively \([O,P]\rho P\) and \(P\rho[P,O]\). For a jump the difference is
\[
 JP\rho P J^\dagger-PJ\rho J^\dagger P
 =[J,P]\rho P J^\dagger+PJ\rho[P,J^\dagger].
\]
All remaining factors have bounded norm. Summing (11) over \(O(L^3)\) terms, using (8) and (9), and absorbing polynomial factors into the exponent yields \(\|\mathcal L(\sigma_b)\|_1\le C e^{-cL}\), uniformly in \(b\). Integrating \(e^{s\mathcal L}\mathcal L(\sigma_b)\) and using trace-norm contraction gives \(\|e^{t\mathcal L}\sigma_b-\sigma_b\|_1\le Ct e^{-cL}\). The initial state passes its readout with certainty, proving (2).

In particular, for \(0<\delta<1/2\) the supremum of times \(t\) such that every \(0\le s\le t\) has worst-case error below \(\delta\) is at least \(\delta e^{cL}/(2C)\). Eventual relaxation makes this lifetime finite at each sufficiently large volume. The conclusion concerns three simultaneous classical bits and does not require or imply protection of phase coherence between their labels.

**Corollary.** The same states and readout satisfy (2) for every Gibbs-preserving Lindblad generator with \(O(L^3)\) Hamiltonian summands and jumps, each uniformly norm bounded and exponentially localized about some edge (rates absorbed into the operators). Indeed products of the jump approximants supply the corresponding approximants for the loss terms. The proof of (11) and the trace-norm calculation then apply unchanged. Eventual relaxation for this broader class would require a separate hypothesis.

## Context

The physical question is discussed by H. Watanabe, [Gibbs-state phases beyond microscopic symmetry breaking](https://arxiv.org/abs/2607.00134). For classical gauge averaging see R. Thorngren, [Perturbatively Stable Self-Correcting Classical Memory from Gauge Averaging](https://arxiv.org/abs/2607.20605). The distinction between point and loop excitations in the three-dimensional model is emphasized in the discussion of C. Yin, Y. Li, V. Khemani and T. Rakovszky, [Provably stable quantum thermal phases of matter](https://arxiv.org/abs/2612.17294). The bath uses the detailed-balance construction discussed by Z. Ding, B. Li and L. Lin, [Efficient quantum Gibbs samplers with Kubo–Martin–Schwinger detailed balance condition](https://arxiv.org/abs/2404.05998). The estimates above are derived directly.

The thermal projection estimate belongs to the family of quantum bottleneck arguments developed in [Gamarnik, Kiani and Zlokapa](https://arxiv.org/abs/2411.04300) and [Rakovszky, Placke, Breuckmann and Khemani](https://arxiv.org/abs/2412.09598). Related perturbative methods include [Xun, Cao and Watanabe](https://arxiv.org/abs/2610.27939) for a classical gauge reference Hamiltonian and [Liu, Ma and Fang](https://arxiv.org/abs/2611.36879) and [De Roeck, Lucas and Vandenbosch](https://arxiv.org/abs/2612.17064) for codes with stronger excitation constraints. The comparison in Sections 2 and 3 works at fixed temperature and keeps both unit-strength check families in the reference Hamiltonian.
