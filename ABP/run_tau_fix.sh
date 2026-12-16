#!/bin/bash

# =====================================================
# CONFIG
# =====================================================

SRC="simulacao_tau_p2_fix.cpp"

EXEC="simulacao_tau_p2_fix"

T=3000

REQ=0.5

N_ENSAIOS=1000 

OUT_DIR="resultados_tau_fix"

# =====================================================
# CPU / OPENMP
# =====================================================

# você disse que possui 16 núcleos físicos

TOTAL_CORES=$(nproc)

# quantidade de processos bash simultâneos
N_JOBS=3

# threads OpenMP por processo
OMP_THREADS=$((TOTAL_CORES / N_JOBS))

# =====================================================
# OPENMP SETTINGS
# =====================================================

export OMP_PROC_BIND=true
export OMP_PLACES=cores

# =====================================================
# FLAG
# =====================================================

USE_SINGLE_K=false

K_VALUE=""

# =====================================================
# ARGUMENTOS
# =====================================================

while getopts "k:" opt; do

case $opt in

k)
    USE_SINGLE_K=true
    K_VALUE=$OPTARG
    ;;

*)
    echo "Uso: $0 [-k valor]"
    exit 1
    ;;

esac

done

# =====================================================
# COMPILAÇÃO
# =====================================================

echo "======================================"
echo "Compilando..."
echo "======================================"

g++ -O3 -ffast-math -march=native -fopenmp -std=c++17 "$SRC" -o "$EXEC"

if [ $? -ne 0 ]; then

    echo "Erro na compilação"

    exit 1
fi

mkdir -p "$OUT_DIR"

# =====================================================
# FUNÇÃO
# =====================================================

run_simulation () {

    local k=$1

    echo "======================================"
    echo "Rodando com k=$k"
    echo "======================================"

    RUN_DIR="$OUT_DIR/k_$k"

    mkdir -p "$RUN_DIR"

    # limpa apenas arquivos deste k

    rm -f "$RUN_DIR"/*.txt

    # diretório temporário isolado

    TMP_DIR=$(mktemp -d)

    # copia executável

    cp "$EXEC" "$TMP_DIR/"

    cd "$TMP_DIR" || exit

    # =========================================
    # OPENMP
    # =========================================

    export OMP_NUM_THREADS=$OMP_THREADS

    echo "Threads OpenMP = $OMP_NUM_THREADS"

    # =========================================
    # EXECUÇÃO
    # =========================================

    START=$(date +%s)

    ./"$EXEC" $T $k $REQ $N_ENSAIOS -g

    END=$(date +%s)

    echo "Tempo k=$k : $((END - START)) s"

    # =========================================
    # MOVE RESULTADOS
    # =========================================

    # mv traj_tau_max.txt "$OLDPWD/$RUN_DIR/" 2>/dev/null
    # mv traj_tau_min.txt "$OLDPWD/$RUN_DIR/" 2>/dev/null
    # mv fc_min.txt "$OLDPWD/$RUN_DIR/" 2>/dev/null
    mv traj_fc_min.txt "$OLDPWD/$RUN_DIR/" 2>/dev/null
    mv Pr_tau_*.txt "$OLDPWD/$RUN_DIR/" 2>/dev/null
    mv fc_vs_tau.txt "$OLDPWD/$RUN_DIR/" 2>/dev/null
    mv tempos_vs_tau.txt "$OLDPWD/$RUN_DIR/" 2>/dev/null

    cd "$OLDPWD" || exit

    rm -rf "$TMP_DIR"

    echo "Finalizado k=$k"
}

# =====================================================
# EXECUÇÃO
# =====================================================

if [ "$USE_SINGLE_K" = true ]; then

    if [ -z "$K_VALUE" ]; then

        echo "Erro: forneça um valor para -k"

        exit 1
    fi

    run_simulation "$K_VALUE"

else

    # =====================================================
    # 50 pontos lineares em k: 0.07 -> 0.20
    # =====================================================

    valores=(0.2)

    # K_MIN=0.075
    # K_MAX=0.19
    # N_PONTOS=50

    # for ((i=0; i<N_PONTOS; i++)); do
    #     k=$(awk -v a="$K_MIN" -v b="$K_MAX" -v i="$i" -v n="$N_PONTOS" \
    #         'BEGIN{printf "%.6f", a + i*(b-a)/(n-1)}')
    #     valores+=("$k")
    # done

    # =========================================
    # PARALELIZAÇÃO CONTROLADA
    # =========================================

    for k in "${valores[@]}"; do

        # espera enquanto atingir limite
        while [ "$(jobs -r | wc -l)" -ge "$N_JOBS" ]; do
            sleep 1
        done

        run_simulation "$k" &
    done

    wait
fi

echo "======================================"
echo "Simulações concluídas!"
echo "======================================"
