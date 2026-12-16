#!/usr/bin/env python3
"""
Comparação numérica ABP vs RTP para duas partículas autopropelidas
em um potencial harmônico 2D.

Modelo:
    dr_i/dt = u0 * n_i(t) - k * r_i

Critério de contato:
    |r1-r2| < 2R

Observáveis:
    - tempo médio de permanência por encontro
    - frequência de encontros por unidade de tempo

Nota sobre tau=0:
    tau=0 é tratado como o limite de persistência muito curta:
    a orientação é sorteada independentemente a cada passo de integração.
    Na prática, esse ponto é uma aproximação dependente de dt, não um
    processo contínuo exato. Para análise quantitativa, reduza dt e
    verifique a convergência.
"""

import argparse
import numpy as np
import matplotlib.pyplot as plt

def simulate_one(model, tau, *, dt, total_time, n_ens, u0, k, R, seed):
    
    rng = np.random.default_rng(seed)
    nsteps = int(round(total_time / dt))
    total_time = nsteps * dt
    contact_distance = R

    # Duas partículas, N ensembles independentes; posições iniciadas na origem.
    pos = np.zeros((n_ens, 2, 2), dtype=float)
    theta = rng.uniform(-np.pi, np.pi, size=(n_ens, 2))

    in_contact = np.zeros(n_ens, dtype=bool)
    durations = np.zeros(n_ens, dtype=float)
    all_durations = []
    n_encounters = 0

    # Tau=0: orientação independente em cada passo (proxy de persistência curta).
    tau_eff = max(float(tau), dt)

    for step in range(nsteps):
        if tau <= 0:
            theta = rng.uniform(-np.pi, np.pi, size=(n_ens, 2))
        elif model == "ABP":
            theta += np.sqrt(2.0 * dt / tau_eff) * rng.normal(size=(n_ens, 2))
        elif model == "RTP":
            # Probabilidade exata de pelo menos um tumble durante dt.
            tumble = rng.random(size=(n_ens, 2)) < (1.0 - np.exp(-dt / tau_eff))
            new_theta = rng.uniform(-np.pi, np.pi, size=(n_ens, 2))
            theta = np.where(tumble, new_theta, theta)
        else:
            raise ValueError("model deve ser 'ABP' ou 'RTP'")

        nvec = np.stack((np.cos(theta), np.sin(theta)), axis=-1)
        pos += (u0 * nvec - k * pos) * dt

        sep = np.linalg.norm(pos[:, 0, :] - pos[:, 1, :], axis=1)
        now_contact = sep < contact_distance

        # Início de um novo encontro
        started = now_contact & ~in_contact
        n_encounters += int(np.count_nonzero(started))

        # Acumula a duração enquanto o par está em contato
        durations[now_contact] += dt

        # Finalização de encontros
        ended = ~now_contact & in_contact
        if np.any(ended):
            all_durations.extend(durations[ended].tolist())
            durations[ended] = 0.0

        in_contact = now_contact

    # Registra os encontros que ainda estavam ativos no final da simulação.
    # Esses encontros são censurados à direita; incluí-los como completos
    # tende a subestimar sua duração média. Aqui, excluímos esses episódios
    # da média, mas eles ainda contam para o número de entradas.
    completed = np.asarray(all_durations, dtype=float)
    mean_duration = float(np.mean(completed)) if completed.size else np.nan
    encounter_frequency = n_encounters / (n_ens * total_time)

    return mean_duration, encounter_frequency, completed.size, n_encounters

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dt", type=float, default=0.01)
    parser.add_argument("--total-time", type=float, default=50000.0)
    parser.add_argument("--ensembles", type=int, default=128)
    parser.add_argument("--u0", type=float, default=1.0)
    parser.add_argument("--k", type=float, default=0.2)
    parser.add_argument("--R", type=float, default=0.5)
    parser.add_argument("--n-tau", type=int, default=21)
    parser.add_argument("--seed", type=int, default=12345)
    parser.add_argument("--output-prefix", default="abp_rtp")
    args = parser.parse_args()

    # Tau=0 é um ponto-limite aproximado; os demais valores cobrem 0.01–100.
    taus = np.concatenate(([0.0], np.geomspace(0.01, 1000.0, args.n_tau - 1)))
    results = {}

    for model_index, model in enumerate(("ABP", "RTP")):
        means, freqs, completed_counts, encounter_counts = [], [], [], []
        for j, tau in enumerate(taus):
            mean_t, freq, n_completed, n_enc = simulate_one(
                model, tau, dt=args.dt, total_time=args.total_time,
                n_ens=args.ensembles, u0=args.u0, k=args.k, R=args.R,
                seed=args.seed + model_index * 100000 + j * 100
            )
            means.append(mean_t)
            freqs.append(freq)
            completed_counts.append(n_completed)
            encounter_counts.append(n_enc)
            print(f"{model:3s} tau={tau:8.4g}  mean duration={mean_t:10.5g}  "
                  f"frequency={freq:10.5g}  completed={n_completed}  entries={n_enc}")
        results[model] = (np.asarray(means), np.asarray(freqs))
    prefix = args.output_prefix
    table = np.column_stack((
        taus,
        results["ABP"][0], results["RTP"][0],
        results["ABP"][1], results["RTP"][1]
    ))
    np.savetxt(prefix + "_dados.csv", table, delimiter=",",
               header="tau,ABP_tempo_medio,RTP_tempo_medio,ABP_frequencia,RTP_frequencia",
               comments="")

    # Plot 1: tempo médio de permanência por encontro
    plt.figure(figsize=(8, 6))
    plt.plot(taus, results["ABP"][0], "o-", label="ABP")
    plt.plot(taus, results["RTP"][0], "s-", label="RTP")
    plt.xscale("log")
    plt.yscale("log")
    plt.xlabel("Tempo de persistência (tau)")
    plt.ylabel("Tempo médio de permanência por encontro")
    plt.title("Duração média dos encontros: ABP vs RTP")
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(prefix + "_tempo_medio.pdf", format='pdf', dpi=200)
    plt.close()

    # Plot 2: frequência de encontros por unidade de tempo
    plt.figure(figsize=(8, 6))
    plt.plot(taus, results["ABP"][1], "o-", label="ABP")
    plt.plot(taus, results["RTP"][1], "s-", label="RTP")
    plt.xlabel("Tempo de persistência (tau)")
    plt.ylabel("Frequência de encontros (por unidade de tempo)")
    plt.xscale("log")
    plt.yscale("log")
    plt.title("Frequência de encontros: ABP vs RTP")
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(prefix + "_frequencia.pdf", format='pdf', dpi=200)
    plt.close()

    print(f"Arquivos salvos: {prefix}_tempo_medio.pdf, {prefix}_frequencia.pdf, {prefix}_dados.csv")

if __name__ == "__main__":
    main()
