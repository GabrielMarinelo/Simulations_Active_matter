#include <iostream>
#include <vector>
#include <cmath>
#include <random>
#include <fstream>
#include <sstream>
#include <limits>
#include <omp.h>

using namespace std;

int main(int argc, char* argv[]) {

    // =========================================
    // ARGUMENTOS
    // =========================================

    if (argc != 6 && argc != 5) {
        cerr << "Uso: " << argv[0] << " T k raio N_ensaios [-g]\n";
        return 1;
    }

    double T              = stod(argv[1]);
    double k              = stod(argv[2]);
    double raio_particula = stod(argv[3]);
    int N_ensaios         = stoi(argv[4]);

    bool ghost_particles = false;

    if (argc == 6) {
        string flag = argv[5];

        if (flag == "-g")
            ghost_particles = true;
    }

    // =========================================
    // PARÂMETROS
    // =========================================

    const int N_particulas = 2;

    const double dt = 1e-3;
    const int Nt = int(T / dt);

    const double k_i = 100.0;
    const double r_max = 1.0 / k;

    // =========================================
    // HISTOGRAMAS
    // =========================================

    const double dr = 0.01;
    const int Nr = ceil(r_max / dr);

    // =========================================
    // TAUS
    // =========================================

    const int L = 200;

    vector<double> tau(L);

    double tau_min = 0.05;
    double tau_max = 50.0;

    for (int i = 0; i < L; i++) {

        double log_val =
            log10(tau_min)
            + (log10(tau_max) - log10(tau_min))
            * i / (L - 1);

        tau[i] = pow(10, log_val);
    }

    // =========================================
    // OUTPUTS
    // =========================================

    ofstream file_fc("fc_vs_tau.txt");
    ofstream file_tempos("tempos_vs_tau.txt");

    // ============================================================
    // TRAJETÓRIA CORRESPONDENTE AO MENOR FC
    // ============================================================

    double fc_min = numeric_limits<double>::max();

    vector<double> trajectory_min;

    double tau_fc_min = 0.0;

    // ============================================================
    // LOOP EM TAU
    // ============================================================

    for (int l = 0; l < L; l++) {

        // ========================================================
        // TAU DA PARTÍCULA 1
        // ========================================================

        double tau_1 = tau[l];

        // ========================================================
        // TAU FIXO DA PARTÍCULA 2
        //
        // beta_2 = k * tau_2 = 1/3
        //
        // therefore:
        //
        // tau_2 = 1/(3*k)
        // ========================================================

        double tau_2 = 1.0 / (3.0 * k);

        // ========================================================
        // COEFICIENTES DE RUÍDO
        // ========================================================

        double coef_noise_1 =
            sqrt(2.0 * dt / tau_1);

        double coef_noise_2 =
            sqrt(2.0 * dt / tau_2);

        // =========================================
        // ACUMULADORES GLOBAIS
        // =========================================

        vector<double> Pr(Nr, 0.0);

        vector<double> fc_ensaios(
            N_ensaios,
            0.0
        );

        double tempo_junto_tau = 0.0;
        double tempo_separado_tau = 0.0;

        // ========================================================
        // TRAJETÓRIA DO ENSAIO 0 PARA ESTE TAU
        // ========================================================

        vector<double> trajectory_current;

        // =========================================
        // PARALELIZAÇÃO
        // =========================================

        #pragma omp parallel
        {

            // =========================================
            // RNG PRIVADO
            // =========================================

            random_device rd;

            mt19937 gen(
                rd() + omp_get_thread_num()
            );

            normal_distribution<> normal(
                0.0,
                1.0
            );

            uniform_real_distribution<> uniform(
                0.0,
                1.0
            );

            // =========================================
            // HISTOGRAMAS PRIVADOS
            // =========================================

            vector<double> Pr_private(
                Nr,
                0.0
            );

            double tempo_junto_private = 0.0;

            double tempo_separado_private = 0.0;

            // =========================================
            // LOOP ENSAIOS
            // =========================================

            #pragma omp for schedule(dynamic)

            for (int j = 0;
                 j < N_ensaios;
                 j++) {

                double fc_ensaio = 0.0;

                // =========================================
                // VARIÁVEIS
                // =========================================

                vector<double> x(
                    N_particulas
                );

                vector<double> y(
                    N_particulas
                );

                vector<double> theta(
                    N_particulas
                );

                vector<double> vx(
                    N_particulas
                );

                vector<double> vy(
                    N_particulas
                );

                vector<double> Fx(
                    N_particulas
                );

                vector<double> Fy(
                    N_particulas
                );

                // =========================================
                // TEMPOS
                // =========================================

                vector<double> duracoes_junto;

                vector<double> duracoes_separado;

                bool estado_junto = false;

                bool inicializado_estado = false;

                double duracao_corrente = 0.0;

                // =========================================
                // CONDIÇÃO INICIAL
                // =========================================

                const int max_attempts = 10000;

                bool configuracao_valida = false;

                while (!configuracao_valida) {

                    configuracao_valida = true;

                    for (int a = 0;
                         a < N_particulas;
                         a++) {

                        bool posicao_valida = false;

                        int attempts = 0;

                        while (!posicao_valida &&
                               attempts < max_attempts) {

                            attempts++;

                            posicao_valida = true;

                            double r =
                                r_max *
                                sqrt(uniform(gen));

                            double ang =
                                2.0 *
                                M_PI *
                                uniform(gen);

                            double x_new =
                                r * cos(ang);

                            double y_new =
                                r * sin(ang);

                            theta[a] =
                                2.0 *
                                M_PI *
                                uniform(gen);

                            for (int b = 0;
                                 b < a;
                                 b++) {

                                double dx =
                                    x_new - x[b];

                                double dy =
                                    y_new - y[b];

                                double dist2 =
                                    dx * dx +
                                    dy * dy;

                                double min_dist =
                                    2.0 *
                                    raio_particula;

                                if (dist2 <
                                    min_dist *
                                    min_dist) {

                                    posicao_valida =
                                        false;

                                    break;
                                }
                            }

                            if (posicao_valida) {

                                x[a] = x_new;

                                y[a] = y_new;
                            }

                            if (!posicao_valida) {

                                configuracao_valida =
                                    false;

                                break;
                            }
                        }
                    }
                }

                // =================================================
                // TRAJETÓRIA
                // =================================================

                // Somente o primeiro ensaio de cada tau
                // será armazenado.

                bool salvar_traj =
                    (j == 0);

                if (salvar_traj) {

                    // tempo inicial

                    trajectory_current.push_back(
                        0.0
                    );

                    for (int a = 0;
                         a < N_particulas;
                         a++) {

                        trajectory_current.push_back(
                            x[a]
                        );

                        trajectory_current.push_back(
                            y[a]
                        );
                    }
                }

                // =========================================
                // LOOP TEMPORAL
                // =========================================

                for (int i = 1;
                     i < Nt;
                     i++) {

                    // =====================================
                    // RUÍDO
                    // =====================================

                    // Particle 1:
                    // tau_1 = tau[l]

                    theta[0] +=
                        coef_noise_1 *
                        normal(gen);

                    // Particle 2:
                    // tau_2 = 1/(3*k)
                    //
                    // Therefore:
                    // beta_2 = k*tau_2 = 1/3

                    theta[1] +=
                        coef_noise_2 *
                        normal(gen);

                    // =====================================
                    // VELOCIDADES
                    // =====================================

                    for (int a = 0;
                         a < N_particulas;
                         a++) {

                        vx[a] =
                            cos(theta[a]);

                        vy[a] =
                            sin(theta[a]);
                    }

                    // =====================================
                    // ZERA FORÇAS
                    // =====================================

                    fill(
                        Fx.begin(),
                        Fx.end(),
                        0.0
                    );

                    fill(
                        Fy.begin(),
                        Fy.end(),
                        0.0
                    );

                    // =====================================
                    // FORÇAS
                    // =====================================

                    if (!ghost_particles) {

                        for (int a = 0;
                             a < N_particulas;
                             a++) {

                            for (int b = a + 1;
                                 b < N_particulas;
                                 b++) {

                                double dx =
                                    x[a] - x[b];

                                double dy =
                                    y[a] - y[b];

                                double dist2 =
                                    dx * dx +
                                    dy * dy;

                                if (dist2 < 1e-24)
                                    continue;

                                double dist =
                                    sqrt(dist2);

                                double overlap =
                                    2.0 *
                                    raio_particula -
                                    dist;

                                if (overlap > 0.0) {

                                    double F =
                                        k_i *
                                        overlap /
                                        dist;

                                    double Fx_pair =
                                        F * dx;

                                    double Fy_pair =
                                        F * dy;

                                    Fx[a] +=
                                        Fx_pair;

                                    Fy[a] +=
                                        Fy_pair;

                                    Fx[b] -=
                                        Fx_pair;

                                    Fy[b] -=
                                        Fy_pair;
                                }
                            }
                        }
                    }

                    // =====================================
                    // UPDATE
                    // =====================================

                    for (int a = 0;
                         a < N_particulas;
                         a++) {

                        x[a] +=
                            vx[a] * dt +
                            Fx[a] * dt -
                            k * dt * x[a];

                        y[a] +=
                            vy[a] * dt +
                            Fy[a] * dt -
                            k * dt * y[a];
                    }

                    // =================================================
                    // SALVA TRAJETÓRIA
                    // =================================================

                    if (salvar_traj &&
                        i % 100 == 0) {

                        trajectory_current.push_back(
                            i * dt
                        );

                        for (int a = 0;
                             a < N_particulas;
                             a++) {

                            trajectory_current.push_back(
                                x[a]
                            );

                            trajectory_current.push_back(
                                y[a]
                            );
                        }
                    }

                    // =========================================
                    // MEDIDAS
                    // =========================================

                    if (i > Nt / 2) {

                        // =====================================
                        // Pr(r)
                        // =====================================

                        for (int a = 0;
                             a < N_particulas;
                             a++) {

                            double r =
                                sqrt(
                                    x[a] * x[a] +
                                    y[a] * y[a]
                                );

                            int bin =
                                int(r / dr);

                            if (bin >= 0 &&
                                bin < Nr) {

                                Pr_private[bin]++;
                            }
                        }

                        // =====================================
                        // CLUSTER
                        // =====================================

                        bool em_encontro = false;

                        for (int a = 0;
                             a < N_particulas;
                             a++) {

                            for (int b = a + 1;
                                 b < N_particulas;
                                 b++) {

                                double dx =
                                    x[a] - x[b];

                                double dy =
                                    y[a] - y[b];

                                double dist2 =
                                    dx * dx +
                                    dy * dy;

                                double rc =
                                    raio_particula;

                                if (dist2 <
                                    rc * rc) {

                                    em_encontro =
                                        true;
                                }
                            }
                        }

                        // =====================================
                        // FC
                        // =====================================

                        if (em_encontro) {

                            fc_ensaio +=
                                1.0;
                        }

                        // =====================================
                        // TEMPOS
                        // =====================================

                        if (!inicializado_estado) {

                            estado_junto =
                                em_encontro;

                            duracao_corrente =
                                dt;

                            inicializado_estado =
                                true;
                        }
                        else {

                            if (em_encontro ==
                                estado_junto) {

                                duracao_corrente +=
                                    dt;
                            }
                            else {

                                if (estado_junto)

                                    duracoes_junto.push_back(
                                        duracao_corrente
                                    );

                                else

                                    duracoes_separado.push_back(
                                        duracao_corrente
                                    );

                                estado_junto =
                                    em_encontro;

                                duracao_corrente =
                                    dt;
                            }
                        }
                    }
                }

                // =========================================
                // FINALIZA
                // =========================================

                if (duracao_corrente > 0.0) {

                    if (estado_junto)

                        duracoes_junto.push_back(
                            duracao_corrente
                        );

                    else

                        duracoes_separado.push_back(
                            duracao_corrente
                        );
                }

                // =========================================
                // MÉDIAS
                // =========================================

                double media_junto = 0.0;

                double media_separado = 0.0;

                for (double v :
                     duracoes_junto) {

                    media_junto += v;
                }

                for (double v :
                     duracoes_separado) {

                    media_separado += v;
                }

                if (!duracoes_junto.empty()) {

                    media_junto /=
                        duracoes_junto.size();
                }

                if (!duracoes_separado.empty()) {

                    media_separado /=
                        duracoes_separado.size();
                }

                tempo_junto_private +=
                    media_junto;

                tempo_separado_private +=
                    media_separado;

                // =========================================
                // FC FINAL
                // =========================================

                int Nt_medidas =
                    Nt -
                    (Nt / 2 + 1);

                fc_ensaio /=
                    Nt_medidas;

                fc_ensaios[j] =
                    fc_ensaio;
            }

            // =========================================
            // REDUÇÃO GLOBAL
            // =========================================

            #pragma omp critical
            {

                tempo_junto_tau +=
                    tempo_junto_private;

                tempo_separado_tau +=
                    tempo_separado_private;

                for (int i = 0;
                     i < Nr;
                     i++) {

                    Pr[i] +=
                        Pr_private[i];
                }
            }
        }

        // =========================================================
        // FC MÉDIO
        // =========================================================

        double fc_medio = 0.0;

        for (double v :
             fc_ensaios) {

            fc_medio += v;
        }

        fc_medio /=
            N_ensaios;

        // =========================================================
        // DESVIO PADRÃO
        // =========================================================

        double fc_std = 0.0;

        for (double v :
             fc_ensaios) {

            fc_std +=
                (v - fc_medio) *
                (v - fc_medio);
        }

        fc_std /=
            (N_ensaios - 1);

        fc_std =
            sqrt(fc_std);

        // =========================================================
        // MÉDIAS DOS TEMPOS
        // =========================================================

        tempo_junto_tau /=
            N_ensaios;

        tempo_separado_tau /=
            N_ensaios;

        // =========================================================
        // SALVA FC
        // =========================================================

        file_fc
            << tau[l]
            << " "
            << fc_medio
            << " "
            << fc_std
            << endl;

        // =========================================================
        // SALVA TEMPOS
        // =========================================================

        file_tempos
            << tau[l]
            << " "
            << tempo_junto_tau
            << " "
            << tempo_separado_tau
            << endl;

        // =========================================================
        // DETECTA NOVO MÍNIMO DE FC
        // =========================================================

        if (fc_medio < fc_min) {

            fc_min =
                fc_medio;

            tau_fc_min =
                tau[l];

            trajectory_min =
                trajectory_current;

            cout
                << "Novo mínimo encontrado: "
                << "tau = "
                << tau_fc_min
                << "   fc = "
                << fc_min
                << endl;
        }

        // =========================================================
        // NORMALIZAÇÃO
        // =========================================================

        double N_pairs =
            N_particulas *
            (N_particulas - 1) /
            2.0;

        double N_samples_Pr =
            (double)(Nt / 2) *
            N_ensaios *
            N_particulas;

        // =========================================================
        // SALVA Pr
        // =========================================================

        ofstream file_Pr(
            "Pr_tau_" +
            to_string(tau[l]) +
            ".txt"
        );

        for (int i = 0;
             i < Nr;
             i++) {

            double r1 =
                i * dr;

            double r2 =
                (i + 1) * dr;

            double r =
                0.5 *
                (r1 + r2);

            double area =
                M_PI *
                (r2 * r2 -
                 r1 * r1);

            double val =
                Pr[i] /
                (N_samples_Pr * area);

            file_Pr
                << r
                << " "
                << val
                << endl;
        }

        file_Pr.close();

        cout
            << "tau = "
            << tau[l]
            << " concluido"
            << endl;
    }

    // =========================================================
    // SALVA TRAJETÓRIA DO MÍNIMO
    // =========================================================

    ofstream traj_min_file(
        "traj_fc_min.txt"
    );

    int trajectory_size =
        1 + 2 * N_particulas;

    for (size_t i = 0;
         i < trajectory_min.size();
         i += trajectory_size) {

        for (int j = 0;
             j < trajectory_size;
             j++) {

            if (j > 0) {
                traj_min_file
                    << " ";
            }

            traj_min_file
                << trajectory_min[i + j];
        }

        traj_min_file
            << endl;
    }

    traj_min_file.close();

    // =========================================================
    // SALVA INFORMAÇÃO SOBRE O MÍNIMO
    // =========================================================

    ofstream file_min(
        "fc_min.txt"
    );

    file_min
        << tau_fc_min
        << " "
        << fc_min
        << endl;

    file_min.close();

    // =========================================================
    // FECHA ARQUIVOS
    // =========================================================

    file_fc.close();

    file_tempos.close();

    return 0;
}