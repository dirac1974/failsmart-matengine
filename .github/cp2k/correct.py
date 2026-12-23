"""Finite-size correction for charged cells: anisotropic point charge plus potential alignment at far atoms
(Freysoldt, Neugebauer, Van de Walle 2009; Kumagai and Oba 2014). Hartree atomic units inside."""
import gzip
import numpy as np
from scipy.special import erfc
BOHR = 0.529177210903; HA = 27.211386245988

def ewald(L, eps, q, r=None):
    """Potential (hartree) of a periodic point charge q at r (bohr); r=None: at the charge itself, self term removed."""
    L = np.asarray(L, float); V = abs(np.linalg.det(L)); B = 2 * np.pi * np.linalg.inv(L).T
    ei = np.linalg.inv(eps); se = np.sqrt(np.linalg.det(eps)); g = 1.8 / V ** (1 / 3) * np.sqrt(np.trace(eps) / 3)
    n = 6; I = np.stack(np.meshgrid(*[np.arange(-n, n + 1)] * 3, indexing="ij"), -1).reshape(-1, 3)
    G = I[(I != 0).any(1)] @ B; Ge = np.einsum("ij,jk,ik->i", G, eps, G)
    r0 = np.zeros((1, 3)) if r is None else np.atleast_2d(r); out = []
    for x in r0:
        rec = (4 * np.pi / V * np.cos(G @ x) * np.exp(-Ge / 4 / g**2) / Ge).sum()
        R = I @ L + x; d = np.sqrt(np.einsum("ij,jk,ik->i", R, ei, R)); keep = d > 1e-8; d = d[keep]
        v = rec + (erfc(g * d) / d).sum() / se - np.pi / V / g**2
        if r is None: v -= 2 * g / np.sqrt(np.pi) / se
        out.append(q * v)
    return out[0] if r is None else np.array(out)

def e_lattice(L, eps, q):
    return -0.5 * q * ewald(L, eps, q)

def read_cube(path):
    op = gzip.open if str(path).endswith("gz") else open
    with op(path, "rt") as f:
        f.readline(); f.readline(); nat = int(f.readline().split()[0]); ax = [f.readline().split() for _ in range(3)]
        n = [int(a[0]) for a in ax]; cell = np.array([[float(x) for x in a[1:]] for a in ax]) * np.array(n)[:, None]
        at = np.array([[float(x) for x in f.readline().split()] for _ in range(nat)])
        v = np.array(f.read().split(), float).reshape(n)
    return cell, at[:, 0].astype(int), at[:, 2:], v

def site_potential(cell, pos, v, width=1.6):
    """Gaussian-averaged potential at each atom, done in reciprocal space (width in bohr)."""
    B = 2 * np.pi * np.linalg.inv(cell).T; vk = np.fft.fftn(v) / v.size
    f = [np.fft.fftfreq(n, 1 / n) for n in v.shape]; I = np.stack(np.meshgrid(*f, indexing="ij"), -1).reshape(-1, 3)
    G2 = ((I @ B) ** 2).sum(1); w = np.exp(-G2 * width**2 / 4); k = w > 1e-7; c = vk.ravel()[k] * w[k]; G = I[k] @ B
    return np.array([(c * np.exp(1j * (G @ p))).sum().real for p in pos])

if __name__ == "__main__":
    a = 10.0; L = np.eye(3) * a
    print("cubic Madelung", -ewald(L, np.eye(3), 1) * a, "expected 2.837297")
    fcc = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]]) * a / 2; print("fcc", -ewald(fcc, np.eye(3) * 5, 1) * a * 5, "expected 4.584862")
    e = np.diag([3.0, 6, 9]); s = np.sqrt(np.diag(e)); L2 = np.diag(s) * a   # rescaled axes make this a cubic problem
    print("anisotropic", -ewald(L2, e, 1) * a * np.sqrt(np.linalg.det(e)), "expected 2.837297")
