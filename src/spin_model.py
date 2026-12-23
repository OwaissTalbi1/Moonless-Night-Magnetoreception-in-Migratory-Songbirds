"""
The spin model: the signalling yield of a CRY4a radical pair for a given field direction.

The pair is two electron spins, one on the flavin (A) and one on the tryptophan (B), coupled to three
nitrogen nuclei: N5 and N10 on the flavin, NE1 on the tryptophan. We build the Hamiltonian (Eq. 14),
add recombination, the signalling reaction and spin relaxation, and solve for the fraction of pairs that
reach the signalling state (Eq. 17).

Steps 3 and 4 and the checks use this file. Step 2 takes the hyperfine tensors from here.
"""
import numpy as np
import scipy.sparse.linalg as sla

FIELD_uT = 54.66                 # Earth's field where the thrushes were released (IGRF, May 2003)
GAMMA_E = 1.76086e11             # electron gyromagnetic ratio, rad s^-1 T^-1

# Hyperfine and dipolar tensors in mT (Benjamin et al. 2025, Table S2; Table 2 of the paper)
A_N5 = np.array([[-0.01470, 0, 0], [0, 0.00280, 0], [0, 0, 1.71925]])
A_N10 = np.array([[0.00501, 0.00019, -0.00812], [0.00019, 0.01550, 0.00777], [-0.00812, 0.00777, 0.57609]])
A_NE1 = np.array([[0.54818, -0.03906, -0.45739], [-0.03906, 0.04261, 0.04645], [-0.45739, 0.04645, 0.45515]])
D_EE = np.array([[-0.32445, -0.19890, 0.42318], [-0.19890, 0.26868, 0.12887], [0.42318, 0.12887, 0.05578]])

# ---- spin operators ------------------------------------------------------------------------------
# Two electrons (spin 1/2, 2 states each) and three nitrogens (spin 1, 3 states each): 108 states
DIMS = [2, 2, 3, 3, 3]
N_STATES = int(np.prod(DIMS))
HALF = (np.array([[0, 1], [1, 0]]) / 2, np.array([[0, -1j], [1j, 0]]) / 2, np.diag([0.5, -0.5]))
ONE = (np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]]) / np.sqrt(2),
       np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]]) / np.sqrt(2),
       np.diag([1.0, 0.0, -1.0]))


def in_full_space(operator, spin):
    """Write the operator of one spin as an operator on all five."""
    out = np.array([[1.0]])
    for i, d in enumerate(DIMS):
        out = np.kron(out, operator if i == spin else np.eye(d))
    return out


S_A = [in_full_space(o, 0) for o in HALF]
S_B = [in_full_space(o, 1) for o in HALF]
I_N5, I_N10, I_NE1 = ([in_full_space(o, k) for o in ONE] for k in (2, 3, 4))


def coupling(S, tensor, I):
    """S . tensor . I"""
    tensor = 0.5 * (tensor + tensor.T)
    return sum(tensor[a, b] * S[a] @ I[b] for a in range(3) for b in range(3))


# The part of the Hamiltonian that does not depend on the field
H_HYPERFINE = GAMMA_E * 1e-3 * (coupling(S_A, A_N5, I_N5) + coupling(S_A, A_N10, I_N10) + coupling(S_B, A_NE1, I_NE1))
H_DIPOLAR = GAMMA_E * 1e-3 * coupling(S_A, D_EE, S_B)
H_STATIC = H_HYPERFINE + H_DIPOLAR

S_TOTAL = [S_A[a] + S_B[a] for a in range(3)]
P_SINGLET = 0.25 * np.eye(N_STATES) - sum(S_A[a] @ S_B[a] for a in range(3))
RHO_START = P_SINGLET / np.trace(P_SINGLET).real         # pairs are born in the singlet state


def signalling_yield(direction, rates):
    """
    Fraction of radical pairs that reach the signalling state.

    direction: unit vector of the field, in the frame of the molecule
    rates:     kR (recombination), kF (signalling), rA and rB (relaxation), in s^-1
    """
    kR, kF, rA, rB = rates
    H = H_STATIC + GAMMA_E * FIELD_uT * 1e-6 * sum(direction[a] * S_TOTAL[a] for a in range(3))

    def liouvillian(x):
        """Everything that changes the density matrix: spin dynamics, reactions and relaxation."""
        X = x.reshape(N_STATES, N_STATES)
        Y = 1j * (H @ X - X @ H) + 0.5 * kR * (P_SINGLET @ X + X @ P_SINGLET) + kF * X
        Y -= rA * (sum(S @ X @ S for S in S_A) - 0.75 * X)
        Y -= rB * (sum(S @ X @ S for S in S_B) - 0.75 * X)
        return Y.ravel()

    # The yield needs the density matrix summed over time, which solves a linear system. The system is
    # large (108^2 unknowns), so we solve it iteratively. We start from a simpler version that has an
    # exact solution (every state decaying at the same mean rate), which makes it converge quickly.
    energies, V = np.linalg.eigh(H)
    Vh = V.conj().T
    simple = 1j * (energies[:, None] - energies[None, :]) + (kF + 0.5 * kR + 0.75 * (rA + rB))

    def simpler_solution(x):
        return (V @ ((Vh @ x.reshape(N_STATES, N_STATES) @ V) / simple) @ Vh).ravel()

    size = (N_STATES ** 2,) * 2
    L = sla.LinearOperator(size, matvec=liouvillian, dtype=complex)
    M = sla.LinearOperator(size, matvec=simpler_solution, dtype=complex)
    start = RHO_START.ravel().astype(complex)
    x = np.zeros_like(start)
    for _ in range(20):
        x, _ = sla.gmres(L, start, x0=x, M=M, rtol=1e-12, atol=0, restart=60, maxiter=1)
        if np.linalg.norm(start - L @ x) <= 1e-9 * np.linalg.norm(start):
            return kF * np.trace(x.reshape(N_STATES, N_STATES)).real
    raise RuntimeError('the yield did not converge')
