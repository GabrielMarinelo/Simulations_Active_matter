import numpy as np
import matplotlib.pyplot as plt
from scipy.special import logsumexp
import os

R = 0.5
u0 = 1.0
k_values = [0.5, 0.2]

tau = np.logspace(np.log10(0.05), np.log10(70.0), 100)

n = 3000
xi = np.linspace(0.0, 1.0 - 1e-7, n)
dx = xi[1] - xi[0]

aa, bb = np.meshgrid(xi, xi, indexing="ij")


def radial_pdf(beta):

    om = np.maximum(1.0 - xi**2, 1e-300)

    logp = ( np.log(np.maximum(xi, 1e-300))- 3.0*np.log(om)- 1.0/(beta*om))
    logp -= logsumexp(logp + np.log(dx))
    p = np.exp(logp)

    p[0] = 0.0
    p /= np.trapz(p, xi)

    return p


def angular_kernel(rho):

    q = np.zeros_like(aa)
    q[rho >= aa + bb] = 1.0

    partial = ((rho > np.abs(aa - bb)) & (rho < aa + bb) & (aa > 0) & (bb > 0))
    c = (aa[partial]**2 + bb[partial]**2 - rho**2)/(2.0*aa[partial]*bb[partial])

    q[partial] = np.arccos(np.clip(c, -1.0, 1.0))/np.pi
    return q


# pasta para salvar os dados
folder = "/home/gabriel/Downloads/numerico/abp"

if not os.path.exists(folder):
    os.makedirs(folder)

curves = {}
mins = {}

for k in k_values:

    rho = R*k/u0
    Q = angular_kernel(rho)
    fc = np.empty_like(tau)

    for i, tp in enumerate(tau):

        p = radial_pdf(k*tp)
        integrand = p[:,None] * p[None,:] * Q
        fc[i] = np.trapz( np.trapz(integrand, xi, axis=1),xi)


    curves[k] = fc


    # salva arquivo txt para cada k
    filename = f"{folder}/fc_k_{k:g}.txt"

    data = np.column_stack((tau, fc))

    np.savetxt(filename, data, fmt="%.10e")

    print("salvo:", filename)

    j = np.argmin(fc)
    mins[k] = (tau[j], fc[j])
