import os
import glob
import numpy as np                                                                                                                                           
import pandas as pd                                     
import scipy.stats as stats
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import matplotlib.animation as animation

# Plot of fc vs tau for different values of k

plt.style.use(['default', 'dark_background'])
plt.figure(figsize=(8,6))

k = 0.1

N_ensaios = 1000

data = pd.read_csv(f'resultados/k_{k}/fc_vs_tau.txt',sep=r'\s+',header=None)

tau = data.iloc[:,0]
fc = data.iloc[:,1]
error = data.iloc[:,2]/np.sqrt(N_ensaios) # erro padrão da média: sigma/sqrt(N)

plt.errorbar(tau, fc, yerr=error,color = 'red', marker = 'o', markersize = 5, linestyle='--', capsize=5)

plt.xlabel(r'$\tau$', size=15)
plt.ylabel(r'$F_{c}$', rotation=0, size=15, labelpad = 15)

plt.vlines(tau[np.argmin(fc)], ymin=fc.min(), ymax=fc.max(), color='blue', linestyle='--', label='tau_min')

plt.legend()
plt.savefig('plots/fc_vs_tau_k_{}.png'.format(k), dpi=300)
plt.show()

# find the minimum value of fc and the corresponding tau

idx_min = np.argmin(fc)
print('tau_min =', tau[idx_min])
print('fc_min =', fc[idx_min])
print(idx_min)

# Plot das distribuições de Pr vs r para diferentes valores de tau

plt.style.use(['default', 'dark_background'])
plt.figure(figsize=(8,6))


distr = 'Pr'

files = glob.glob(f'resultados/k_{k}/{distr}_tau_*.txt')
files = sorted( files, key=lambda x: float(x.split('_tau_')[1].replace('.txt', '')))

indices = range(0, len(files), 5)

for i in indices:

    data = np.loadtxt(files[i])

    r = data[:,0]
    g = data[:,1]

    mask = r >= 0.0

    # extract tau value from filename
    tau = files[i].split('_tau_')[1].replace('.txt', '')

    plt.plot(r[mask], g[mask], label=rf'$\tau = {float(tau):.1f}$'.format(tau))

plt.title(distr + ' vs r')

plt.legend()
plt.xlabel('r', size=15)

plt.savefig('plots/{}_vs_r_k_{}.png'.format(distr, k), dpi=300)
plt.show()

# Gráfico de tempo vs tau 

data = pd.read_csv('resultados/k_{}/tempos_vs_tau.txt'.format(k), sep=r'\s+', header=None)

# separa colunas
tau = data.iloc[:, 0]
t1 = data.iloc[:, 1]
t2 = data.iloc[:, 2]

plt.style.use(['default', 'dark_background'])
plt.figure(figsize = (8,6))

plt.plot(tau, t1, 'o', label = 'TEMPO junto')
plt.plot(tau, t2, 's', label = 'TEMPO separado')

plt.yscale('log')
plt.xscale('log')

plt.xlabel(r'$\tau$', size = 15)
plt.ylabel('T', rotation = 0, size = 15, labelpad = 15)

plt.vlines(tau[idx_min], 0, max(t1.max(), t2.max()), color='red', linestyle='--', label=r'$\tau_{min}$')

plt.legend(fontsize = 12)

plt.tight_layout()
plt.savefig('plots/tempos_vs_tau_k_{}.png'.format(k), dpi=300)
plt.show()