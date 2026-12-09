import numpy as np
import matplotlib.pyplot as plt

# dados do problema (tabela 3)
L = 0.30          # tamanho da barra [m]
k = 50.0          # condutividade termica do metal [W/(m·K)]
Ac = 1.0e-4       # area da secao [m²]
P = 0.040         # perimetro [m]
h = 20.0          # coef. de conveccao [W/(m²·K)]
T_inf = 25.0      # temp. ambiente [°C]
N = 20            # qtd de volumes / aquecedores
dT_ref = 60.0     # escala de temp. [K]
Q_ref = 1.0       # escala de potencia [W]

# dividindo a barra nos N volumes
dx = L / N
x = np.array([(i - 0.5) * dx for i in range(1, N + 1)])

# temperatura desejada (gaussiana no meio da barra)
Td = T_inf + 60.0 * np.exp(-((x - L / 2.0) / (0.20 * L)) ** 2)

# condutancias termicas [W/K]
G = k * Ac / dx
C = h * P * dx


# monta as diagonais da matriz tridiagonal A
def montar_diagonais_A(N, G, C):
    sub = np.full(N - 1, -G, dtype=float)
    diag = np.full(N, 2.0 * G + C, dtype=float)
    diag[0] = G + C
    diag[-1] = G + C
    sup = np.full(N - 1, -G, dtype=float)
    return sub, diag, sup


# algoritmo de thomas (TDMA) pra resolver o sistema sem inverter A
def resolver_thomas(sub, diag, sup, rhs):
    n = len(rhs)
    a = sub.copy()
    b = diag.copy()
    c = sup.copy()
    d = rhs.astype(float).copy()

    # ida (eliminacao)
    for i in range(1, n):
        m = a[i - 1] / b[i - 1]
        b[i] -= m * c[i - 1]
        d[i] -= m * d[i - 1]

    # volta (substituicao)
    u = np.zeros(n, dtype=float)
    u[-1] = d[-1] / b[-1]
    for i in range(n - 2, -1, -1):
        u[i] = (d[i] - c[i] * u[i + 1]) / b[i]

    return u


# entra com as potencias Q e devolve as temperaturas T
def resolver_modelo_termico(Q, sub, diag, sup, C, T_inf):
    rhs = Q + C * T_inf * np.ones_like(Q)
    return resolver_thomas(sub, diag, sup, rhs)


# calcula a funcao objetivo J e o gradiente
def avaliar_J_e_gradiente(Q, sub, diag, sup, C, T_inf, Td, dT_ref, Q_ref, lam):
    # acha as temperaturas
    T = resolver_modelo_termico(Q, sub, diag, sup, C, T_inf)

    # diferenca pra temp desejada
    r = T - Td

    # valor de J
    J = 0.5 * np.dot(r, r) / (dT_ref ** 2) + 0.5 * lam * np.dot(Q, Q) / (Q_ref ** 2)

    # resolve o segundo sistema pro vetor auxiliar p
    p = resolver_thomas(sub, diag, sup, r / (dT_ref ** 2))

    # monta o gradiente
    grad = p + (lam / (Q_ref ** 2)) * Q

    return J, grad, T


# gradiente descendente com passo otimo
def otimizar_potencias(lam, tol=1e-6, maxiter=10000):
    sub, diag, sup = montar_diagonais_A(N, G, C)
    Q = np.zeros(N, dtype=float)
    hist_J = []
    hist_norm_g = []

    for it in range(maxiter):
        J, g, T = avaliar_J_e_gradiente(Q, sub, diag, sup, C, T_inf, Td, dT_ref, Q_ref, lam)
        norm_g = np.sqrt(np.dot(g, g))

        hist_J.append(J)
        hist_norm_g.append(norm_g)

        # ve se ja convergiu
        if norm_g < tol:
            return {
                "convergiu": True,
                "iteracoes": it,
                "Q_otimo": Q,
                "T_otimo": T,
                "J0": hist_J[0],
                "J_otimo": J,
                "norm_g_final": norm_g,
                "hist_J": np.array(hist_J),
                "hist_norm_g": np.array(hist_norm_g),
            }

        # terceiro sistema linear pro vetor z
        z = resolver_thomas(sub, diag, sup, g)

        # passo otimo alpha
        gg = np.dot(g, g)
        zz = np.dot(z, z)
        alpha = gg / (zz / (dT_ref ** 2) + (lam / (Q_ref ** 2)) * gg)

        # atualiza Q
        Q = Q - alpha * g

    print(f"Aviso: método não convergiu em {maxiter} iterações para lambda = {lam}.")
    return None


if __name__ == "__main__":
    sub, diag, sup = montar_diagonais_A(N, G, C)

    # teste 1: com Q = 0 tem que dar tudo igual a T_inf
    T_zero = resolver_modelo_termico(np.zeros(N), sub, diag, sup, C, T_inf)
    erro_equilibrio = np.max(np.abs(T_zero - T_inf))
    print(f"[Teste 1] Erro máximo |T(Q=0) - T_inf|: {erro_equilibrio:.2e} °C")

    # teste 2: checando o gradiente por diferencas finitas
    Q_teste = np.full(N, 0.5)
    lam_base = 0.02
    eps = 1e-5
    _, g_analitico, _ = avaliar_J_e_gradiente(
        Q_teste, sub, diag, sup, C, T_inf, Td, dT_ref, Q_ref, lam_base
    )
    print("\n[Teste 2] Verificação do gradiente (Q_i = 0.5 W, lambda = 0.02):")
    for idx in [0, 9, 19]:
        Qp = Q_teste.copy(); Qp[idx] += eps
        Qm = Q_teste.copy(); Qm[idx] -= eps
        Jp, _, _ = avaliar_J_e_gradiente(Qp, sub, diag, sup, C, T_inf, Td, dT_ref, Q_ref, lam_base)
        Jm, _, _ = avaliar_J_e_gradiente(Qm, sub, diag, sup, C, T_inf, Td, dT_ref, Q_ref, lam_base)
        g_df = (Jp - Jm) / (2.0 * eps)
        print(f"  i = {idx+1:2d} | Analítico: {g_analitico[idx]:.10f} | Dif. Finitas: {g_df:.10f} | Erro: {abs(g_analitico[idx]-g_df):.2e}")

    # rodando pra cada valor de lambda pedido
    lambdas = [0.001, 0.02, 0.2]
    resultados = {}

    print("\n[Parte 3 e 4] Resumo da Otimização:")
    print("-" * 82)
    print(f"{'lambda':>8} | {'Iterações':>9} | {'J(Q0)':>10} | {'J(Q*)':>10} | {'||∇J||_2':>10} | {'E_T [K]':>9} | {'||Q*||_2 [W]':>11}")
    print("-" * 82)

    for lam in lambdas:
        res = otimizar_potencias(lam)
        resultados[lam] = res
        E_T = np.sqrt(np.mean((res["T_otimo"] - Td) ** 2))
        norm_Q = np.linalg.norm(res["Q_otimo"])
        print(
            f"{lam:8.3f} | {res['iteracoes']:9d} | {res['J0']:10.6f} | "
            f"{res['J_otimo']:10.6f} | {res['norm_g_final']:10.2e} | {E_T:9.4f} | {norm_Q:11.4f}"
        )
    print("-" * 82)

    print("\nVetor ótimo Q* [W] para o caso padrão (lambda = 0.02):")
    for i, (xi, qi) in enumerate(zip(x, resultados[0.02]["Q_otimo"]), start=1):
        print(f"  Volume {i:2d} (x = {xi:.4f} m): Q* = {qi:+.4f} W")

    # plotando os 3 graficos
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))

    # grafico das temperaturas
    axes[0].plot(x * 100, Td, "k--", linewidth=2, label=r"$T_d(x)$ (Desejado)")
    for lam in lambdas:
        axes[0].plot(x * 100, resultados[lam]["T_otimo"], marker="o", markersize=4, label=rf"$\lambda = {lam}$")
    axes[0].set_title("(a) Perfis de Temperatura ao Longo da Barra")
    axes[0].set_xlabel("Posição x [cm]")
    axes[0].set_ylabel("Temperatura [°C]")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend()

    # grafico das potencias
    axes[1].axhline(0, color="gray", linestyle=":", linewidth=1)
    for lam in lambdas:
        axes[1].plot(x * 100, resultados[lam]["Q_otimo"], marker="s", markersize=4, label=rf"$\lambda = {lam}$")
    axes[1].set_title(r"(b) Distribuição Ótima de Potências $Q_i^*$")
    axes[1].set_xlabel("Posição x [cm]")
    axes[1].set_ylabel("Potência $Q_i$ [W]")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend()

    # grafico de convergencia de J
    for lam in lambdas:
        axes[2].semilogy(resultados[lam]["hist_J"], linewidth=1.8, label=rf"$\lambda = {lam}$")
    axes[2].set_title(r"(c) Convergência da Função Objetivo $J(Q^{(m)})$")
    axes[2].set_xlabel("Iteração m")
    axes[2].set_ylabel(r"$J(Q^{(m)})$ (escala log)")
    axes[2].grid(True, which="both", alpha=0.3)
    axes[2].legend()

    plt.tight_layout()
    plt.savefig("resultados_ppc4.png", dpi=300)
    plt.show()