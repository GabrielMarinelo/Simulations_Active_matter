
import numpy as np
import matplotlib.pyplot as plt

# ============================================================
# Parâmetros
# ============================================================

R = 0.5
u0 = 1.0
k = 0.2

tau_values = np.logspace(np.log10(0.05), np.log10(70.0), 100)

rho = R * k / u0

# ============================================================
# Quadratura de Gauss-Legendre
# ============================================================
nq = 1000

z, w = np.polynomial.legendre.leggauss(nq)

# Transformação dos pontos para o intervalo [0, 1]
u = (z + 1.0) / 2.0
w = w / 2.0

U, V = np.meshgrid(u, u, indexing="ij")
W2 = w[:, None] * w[None, :]

# ============================================================
# Cálculo numérico de fc
# ============================================================
fc_values = []

for tau in tau_values:

    # alpha = gamma/k, com gamma = 1/tau
    alpha = 1.0 / (k * tau)

    # Inversa da CDF da distribuição radial RTP:
    # p(x) = 2 alpha x (1 - x^2)^(alpha - 1)
    x = np.sqrt(1.0 - (1.0 - u)**(1.0 / alpha))

    a, b = np.meshgrid(x, x, indexing="ij")

    # Kernel angular: probabilidade de d < rho
    Q = np.zeros_like(a)

    Q[rho >= a + b] = 1.0

    partial = (
        (rho > np.abs(a - b))
        & (rho < a + b)
        & (a > 0)
        & (b > 0)
    )

    c = (
        a[partial]**2
        + b[partial]**2
        - rho**2
    ) / (2.0 * a[partial] * b[partial])

    Q[partial] = np.arccos(
        np.clip(c, -1.0, 1.0)
    ) / np.pi

    # Integração dupla por quadratura de Gauss-Legendre
    fc = np.sum(W2 * Q)

    fc_values.append(fc)

fc_values = np.array(fc_values)

# Salvar os dados numéricos

filename = f"/home/gabriel/Downloads/numerico/rtp/fc_k_{k}.txt"
np.savetxt(filename, np.column_stack((tau_values, fc_values)))
print("salvo:", filename)

