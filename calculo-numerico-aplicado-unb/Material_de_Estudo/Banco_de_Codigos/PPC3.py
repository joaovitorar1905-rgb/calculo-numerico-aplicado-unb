# PPC3 - Calculo Numerico Aplicado
# Conducao transiente unidimensional em uma parede plana.
#
# O programa:
# 1) resolve a conducao sem geracao interna pelo metodo implicito;
# 2) compara a solucao numerica com uma solucao analitica em serie;
# 3) repete a simulacao com geracao interna de calor;
# 4) apresenta graficos dos resultados.
#
# Bibliotecas utilizadas:
# - NumPy: vetores e operacoes numericas;
# - Matplotlib: graficos.
#
# O SciPy NAO e utilizado.
# O algoritmo de Thomas e implementado manualmente para resolver
# o sistema tridiagonal, conforme a proposta didatica da atividade.

import math
import numpy as np
import matplotlib.pyplot as plt

# ============================================================
# 1. PARAMETROS DO PROBLEMA
# ============================================================
# Estes valores sao ilustrativos e podem ser alterados conforme
# a aplicacao fisica escolhida e as propriedades pesquisadas.
k = 3.0              # condutividade termica [W/(m K)]
rho = 10970.0        # massa especifica [kg/m^3]
cp = 300.0           # calor especifico [J/(kg K)]
h = 1000.0           # coeficiente de conveccao [W/(m^2 K)]
L = 0.005            # distancia do plano de simetria ate a superficie [m]
Ti = 600.0           # temperatura inicial uniforme [graus C]
T_inf = 300.0         # temperatura do fluido [graus C]
q_geracao = 1.0e7    # geracao volumetrica [W/m^3]

numero_nos = 7
numero_intervalos = numero_nos - 1

# Propriedades e parametros numericos calculados.
dx = L / numero_intervalos
alpha = k / (rho * cp)       # difusividade termica [m^2/s]
Bi = h * L / k               # numero de Biot baseado em L
Fo_passo = 0.05              # numero de Fourier escolhido por passo
dt = Fo_passo * dx**2 / alpha
tempo_desejado = 20.0         # tempo total aproximado da simulacao [s]
numero_passos = int(tempo_desejado / dt)
tempo_final = numero_passos * dt

# np.linspace cria um vetor de posicoes igualmente espacadas.
posicoes = np.linspace(0.0, L, numero_nos)

print("PARAMETROS DO PROBLEMA")
print(f"alpha = {alpha:.6e} m^2/s")
print(f"Bi = {Bi:.6f}")
print(f"dx = {dx:.6e} m")
print(f"dt = {dt:.6f} s")
print(f"Numero de passos = {numero_passos}")
print(f"Tempo final = {tempo_final:.6f} s")


# ============================================================
# 2. ALGORITMO DE THOMAS
# ============================================================
def thomas(a, b, c, d):
    """
    Resolve um sistema tridiagonal A*x = d.

    a: diagonal inferior
    b: diagonal principal
    c: diagonal superior
    d: vetor do lado direito

    O algoritmo e implementado manualmente. O NumPy e usado apenas
    para armazenar e copiar os vetores numericos.
    """
    # Copias evitam modificar os vetores recebidos pela funcao.
    aa = np.array(a, dtype=float, copy=True)
    bb = np.array(b, dtype=float, copy=True)
    cc = np.array(c, dtype=float, copy=True)
    dd = np.array(d, dtype=float, copy=True)

    n = len(bb)

    # Eliminacao progressiva: remove os termos abaixo da diagonal.
    for i in range(1, n):
        multiplicador = aa[i] / bb[i - 1]
        bb[i] = bb[i] - multiplicador * cc[i - 1]
        dd[i] = dd[i] - multiplicador * dd[i - 1]

    # Substituicao regressiva: calcula as incognitas de tras para frente.
    x = np.zeros(n)
    x[n - 1] = dd[n - 1] / bb[n - 1]

    for i in range(n - 2, -1, -1):
        x[i] = (dd[i] - cc[i] * x[i + 1]) / bb[i]

    return x


# ============================================================
# 3. UM PASSO DO METODO IMPLICITO DE DIFERENCAS FINITAS
# ============================================================
def avancar_temperatura(T_atual, qdot):
    """
    Calcula o perfil de temperatura no proximo instante.

    T_atual: vetor com as temperaturas no instante atual [graus C]
    qdot: geracao interna volumetrica [W/m^3]
    """
    # Numero de Fourier associado ao passo temporal.
    r = alpha * dt / dx**2

    # Forma adimensional associada a uma celula da malha.
    Bi_malha = h * dx / k

    # Contribuicao da geracao interna em unidades de temperatura.
    fonte = qdot * dt / (rho * cp)

    # Vetores das tres diagonais e do lado direito do sistema.
    a = np.zeros(numero_nos)
    b = np.zeros(numero_nos)
    c = np.zeros(numero_nos)
    d = np.zeros(numero_nos)

    # No 0: plano de simetria no centro da parede.
    # A condicao de simetria implica fluxo de calor nulo.
    b[0] = 1.0 + 2.0 * r
    c[0] = -2.0 * r
    d[0] = T_atual[0] + fonte

    # Nos internos: conducao para os dois nos vizinhos.
    for i in range(1, numero_nos - 1):
        a[i] = -r
        b[i] = 1.0 + 2.0 * r
        c[i] = -r
        d[i] = T_atual[i] + fonte

    # Ultimo no: superficie exposta a conveccao com o fluido.
    i = numero_nos - 1
    a[i] = -2.0 * r
    b[i] = 1.0 + 2.0 * r + 2.0 * r * Bi_malha
    d[i] = T_atual[i] + 2.0 * r * Bi_malha * T_inf + fonte

    # Resolve o sistema tridiagonal e devolve o novo perfil.
    return thomas(a, b, c, d)


# ============================================================
# 4. SIMULACAO AO LONGO DO TEMPO
# ============================================================
def simular(qdot):
    """
    Parte de uma temperatura uniforme Ti e calcula todos os passos.
    O resultado e uma matriz: cada linha corresponde a um instante
    e cada coluna corresponde a um no da parede.
    """
    T = np.full(numero_nos, Ti, dtype=float)
    historico = np.zeros((numero_passos + 1, numero_nos))
    historico[0, :] = T

    for passo in range(numero_passos):
        T = avancar_temperatura(T, qdot)
        historico[passo + 1, :] = T

    return historico


# ============================================================
# 5. SOLUCAO ANALITICA PARA qdot = 0
# ============================================================
def funcao_caracteristica(lam):
    """
    Equacao caracteristica dos autovalores:
    lambda * tan(lambda) = Bi.
    """
    return lam * math.tan(lam) - Bi


def calcular_autovalor(n, iteracoes=80):
    """
    Encontra o n-esimo autovalor pelo metodo da bissecao.
    A raiz n fica no intervalo (n*pi, n*pi + pi/2).
    """
    inferior = n * math.pi + 1.0e-10
    superior = n * math.pi + math.pi / 2.0 - 1.0e-10
    f_inferior = funcao_caracteristica(inferior)

    for _ in range(iteracoes):
        meio = (inferior + superior) / 2.0
        f_meio = funcao_caracteristica(meio)

        if f_inferior * f_meio <= 0.0:
            superior = meio
        else:
            inferior = meio
            f_inferior = f_meio

    return (inferior + superior) / 2.0


def temperatura_exata(x, tempo, numero_termos=40):
    """
    Calcula a temperatura pela solucao analitica em serie para
    uma parede plana com conveccao na superficie e sem geracao.
    """
    x_adim = x / L
    Fo = alpha * tempo / L**2
    theta = 0.0

    for n in range(numero_termos):
        lam = calcular_autovalor(n)
        coef = 4.0 * math.sin(lam) / (2.0 * lam + math.sin(2.0 * lam))
        theta += coef * math.cos(lam * x_adim) * math.exp(-lam**2 * Fo)

    return T_inf + (Ti - T_inf) * theta


# ============================================================
# 6. ITEM 1: VALIDACAO SEM GERACAO INTERNA
# ============================================================
historico_sem = simular(0.0)
T_numerica = historico_sem[-1, :]

# Calcula a solucao analitica nas mesmas posicoes da malha.
T_exata = np.array([
    temperatura_exata(x, tempo_final) for x in posicoes
])

# np.abs calcula os erros absolutos ponto a ponto.
erros = np.abs(T_numerica - T_exata)

print("\nVALIDACAO SEM GERACAO INTERNA")
print("Posicao (m) | Numerica (C) | Exata (C) | Erro absoluto (C)")
for i in range(numero_nos):
    print(
        f"{posicoes[i]:11.6f} | {T_numerica[i]:12.4f} | "
        f"{T_exata[i]:9.4f} | {erros[i]:17.6f}"
    )

print(f"Erro absoluto maximo = {np.max(erros):.6f} graus C")


# ============================================================
# 7. ITEM 2: SIMULACAO COM GERACAO INTERNA
# ============================================================
historico_com = simular(q_geracao)
T_com_geracao = historico_com[-1, :]

print("\nTEMPERATURAS FINAIS COM GERACAO INTERNA")
for i in range(numero_nos):
    print(
        f"No {i + 1}, x = {posicoes[i]:.6f} m: "
        f"T = {T_com_geracao[i]:.4f} C"
    )


# ============================================================
# 8. ITEM 3: GRAFICOS DOS RESULTADOS
# ============================================================
# Conversao das posicoes para milimetros para facilitar a leitura.
x_mm = posicoes * 1000.0

# np.arange cria os instantes correspondentes ao historico.
tempos = np.arange(numero_passos + 1) * dt

# Grafico 1: comparacao entre a solucao numerica e a analitica.
plt.figure()
plt.plot(x_mm, T_numerica, "o-", label="Numerico - implicito")
plt.plot(x_mm, T_exata, "s--", label="Analitico - serie")
plt.xlabel("Posicao x (mm)")
plt.ylabel("Temperatura (graus C)")
plt.title("Validacao sem geracao interna")
plt.grid(True)
plt.legend()
plt.tight_layout()

# Grafico 2: efeito da geracao interna no perfil final.
plt.figure()
plt.plot(x_mm, T_numerica, "o-", label="Sem geracao interna")
plt.plot(x_mm, T_com_geracao, "s-", label="Com geracao interna")
plt.xlabel("Posicao x (mm)")
plt.ylabel("Temperatura (graus C)")
plt.title("Efeito da geracao interna de calor")
plt.grid(True)
plt.legend()
plt.tight_layout()

# Grafico 3: evolucao temporal no centro e na superficie.
plt.figure()
plt.plot(tempos, historico_sem[:, 0], label="Centro - sem geracao")
plt.plot(tempos, historico_sem[:, -1], label="Superficie - sem geracao")
plt.plot(tempos, historico_com[:, 0], "--", label="Centro - com geracao")
plt.plot(tempos, historico_com[:, -1], "--", label="Superficie - com geracao")
plt.xlabel("Tempo (s)")
plt.ylabel("Temperatura (graus C)")
plt.title("Evolucao temporal da temperatura")
plt.grid(True)
plt.legend()
plt.tight_layout()

# Mostra as tres figuras.
plt.show()
