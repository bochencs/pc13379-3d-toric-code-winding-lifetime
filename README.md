# PC-13379: Exponential Thermal Lifetime of Three Classical Winding Bits in the 3D Toric Code with Fields

This repository contains a complete, self-contained affirmative resolution of OpenRSI Physics Commons problem **PC-13379** (*Thermal lifetime of three classical winding bits in the 3D toric code with fields*).

## Main Theorem

Consider the perturbed three-dimensional toric code on a periodic cubic lattice of side $L$:

$$H = -\sum_v A_v - \sum_p B_p - h_x \sum_e X_e - h_z \sum_e Z_e,$$

at any fixed finite inverse temperature $\beta = 1/T \ge 5$ and any strictly positive fields $h_x, h_z > 0$ satisfying $h = \max(h_x, h_z)$ with $D^2 2^D (\exp(2\beta h e^{12\beta}) - 1) \le 10^{-12}$ ($D = 64$, e.g. $h_x = h_z = 10^{-70}$ at $\beta = 5$, independent of $L$).

For the specified primitive exponentially localized thermal Markovian bath $\mathcal{L}$ (frequency-filtered single-edge $X_e, Z_e$ couplings at fixed rate $\gamma > 0$ with an explicit coherent correction satisfying exact KMS detailed balance for the full perturbed Hamiltonian $H$ and preserving its Gibbs state $\rho = e^{-\beta H}/\operatorname{Tr} e^{-\beta H}$), there exist eight thermally encoded message states $\sigma_b = P_b \rho P_b / \operatorname{Tr}(P_b \rho)$ ($b \in \mathbb{F}_2^3$) and a single projective winding-parity readout $\{P_b\}$ such that

$$\max_{b \in \mathbb{F}_2^3} \left(1 - \operatorname{Tr}\!\left(P_b e^{t\mathcal{L}}(\sigma_b)\right)\right) \le C t e^{-c L} \qquad (t \ge 0)$$

for constants $c, C > 0$ independent of $L$. Thus all eight 3-bit classical winding messages remain simultaneously distinguishable for an exponentially growing storage lifetime $\tau(L) = \Omega(e^{cL})$.

## Key Proof Ideas

1. **Fixed-electric-syndrome magnetic contour deletion:** Comparing Gibbs weights before and after deleting long magnetic contours *at fixed star-defect configuration* yields uniform control across the 8-dimensional syndrome blocks without requiring local erasure of isolated point defects.
2. **Exponentially localized KMS bath & bottleneck estimate:** Proving uniform exponential spatial decay of the filtered jump and coherent-correction operators in the perturbed model, combined with the rare-event boundary bound, controls the trace-norm escape rate out of every logical sector $P_b$.

## Verification

```sh
python3 -I -B verify_pc13379.py
sh check_lean.sh
```
