# A codebase for augmented trotter formulae

The optimal trotter formula which is correct to order $t^4$, is:

$$
    e^{t(A+B)} \approx e^{t \lambda_1 A / 2} e^{t \lambda_1 B} e^{t (\lambda_1 + \lambda_2) A / 2} e^{t \lambda_2 B}e^{t (\lambda_2 + \lambda_1) A / 2} e^{t \lambda_1 B} e^{t \lambda_1 A / 2}
$$

with $\lambda_2 = -\sqrt[3]{2} \lambda_1 = -\sqrt[3]{2} / (2 -\sqrt[3]{2}) $.

However, assuming access to the commutators $[A,[A,B]]$ and $[B,[A,B]]$, we can get a shorter formulae:

$$
    e^{t(A+B)} = e^{t A / 2} e^{t B/2} e^{\frac{t^3}{24} [A,[A,B]]} e^{\frac{t^3}{12} [B,[A,B]]} e^{t  B / 2} e^{t A / 2} + O(t^5)
$$

or alternatively:

$$
    e^{t(A+B)} = e^{\frac{t^2}{24}[B,A]}e^{t A / 2} e^{t B/2} e^{\frac{it^3}{24} [B,[B,A]]} e^{t  B / 2} e^{t A / 2}e^{-\frac{t^2}{24}[B,A]} + O(t^5).
$$

Here we investigate if these formulae can be used to reduce resource requirements of quantum simulations. We provide functions for computing resources for both Hamiltonian simulation and quantum phase estimation. We are focused on $T$-gate counts and depth.

## Transverse Field Ising Model (TFIM)

The Hamiltonian is given by 

$$
	H = \sum_{ij} J_{ij}Z_iZ_j + \sum_i v_i X_i.
$$

When the number of trotter steps is larger, our trotter steps are around 60% shorter than Suzuki-Trotter. Resource Estimates can be found in the notebook "TFIM_simulations.ipynb"

## Fermi-Hubbard Model

The Hamiltonian is given by:

$$
	H = \tau \sum_{ij, \sigma}R_{ij} a_{i\sigma}^{\dagger}a_{j\sigma} + U \sum_i n_{i\uparrow}n_{i\downarrow},
$$

where $R_{ij}$ is some matrix, often the adjacency matrix of a graph. Resource estimates for the honeycomb lattice can be found in the files "anisotropic_honeycomb_lattice.ipynb" (anisotropic hopping parameter) and "honeycomb_lattice.ipynb" (isotropic hopping parameter). For square and cubic lattices resource estimates can be found in the files "square_lattice.ipynb" and "split_FFFT.ipynb". 

CX-counts are only reliable within "square_lattice.ipynb", as that is the only system for which the fswap networks have been computed.