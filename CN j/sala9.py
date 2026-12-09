# ATIVIDADE 9 - OTIMIZACAO UNIDIMENSIONAL DA ESPESSURA DE ISOLAMENTO TERMICO
# Calculo Numerico Aplicado
#
# Modelo e parametros conforme o enunciado:
# r1 = 0.040 m; L = 20 m; Ti = 180 C; Tinf = 40 C
# k = 0.045 W/(m K); h = 12 W/(m2 K); t = 30000 h
# pE = 0.70 R$/kWh; cI = 9000 R$/m3; 0 <= e <= 0.12 m
#
# O programa compara razao aurea e interpolacao quadratica, contabiliza
# avaliacoes da funcao objetivo e investiga diferentes precos de energia.

import math

# ------------------------- Dados do problema -------------------------

r1 = 0.040
L = 20.0
Ti = 180.0
TINF = 40.0
k = 0.045
h = 12.0
tempo_h = 30000.0
pE = 0.70
cI = 9000.0

E_MIN = 0.0
E_MAX = 0.12
TOL = 1.0e-6
MAX_ITER = 200


# ---------------------- Modelo fisico e economico ---------------------

def perda_calor_por_metro(e):
    """Retorna q'(e), em W/m, para uma espessura e em metros."""
    if e < 0.0:
        raise ValueError("A espessura nao pode ser negativa.")

    r2 = r1 + e
    rcond = math.log(r2 / r1) / (2.0 * math.pi * k)
    rconv = 1.0 / (2.0 * math.pi * h * r2)
    return (Ti - TINF) / (rcond + rconv)


def custos(e, preco_energia=pE):
    """Retorna (CE, CI, Ctotal), todos em reais."""
    q_linha = perda_calor_por_metro(e)
    ce = preco_energia * L * q_linha * tempo_h / 1000.0
    ci = cI * math.pi * L * ((r1 + e) ** 2 - r1 ** 2)
    return ce, ci, ce + ci


def custo_total(e, preco_energia=pE):
    return custos(e, preco_energia)[2]


# -------------------------- Exploracao inicial ------------------------

print("=" * 72)
print("ATIVIDADE 9 - OTIMIZACAO DO ISOLAMENTO TERMICO")
print("=" * 72)
print("\nAvaliacao dos custos para as espessuras solicitadas:")
print(" e (m)       CE (R$)          CI (R$)          Ctotal (R$)")
for e in (0.00, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12):
    ce, ci, ct = custos(e)
    print(f"{e:6.2f}   {ce:14.4f}   {ci:14.4f}   {ct:14.4f}")


# --------------------------- Razao aurea -------------------------------

def razao_aurea(a, b, tol, max_iter, preco_energia=pE):
    """Minimiza o custo no intervalo [a,b] pelo metodo da razao aurea."""
    tau = (math.sqrt(5.0) - 1.0) / 2.0
    x1 = b - tau * (b - a)
    x2 = a + tau * (b - a)

    avaliacoes = 2
    f1 = custo_total(x1, preco_energia)
    f2 = custo_total(x2, preco_energia)
    iteracoes = 0

    while abs(b - a) > tol and iteracoes < max_iter:
        if f1 > f2:
            a = x1
            x1 = x2
            f1 = f2
            x2 = a + tau * (b - a)
            f2 = custo_total(x2, preco_energia)
            avaliacoes += 1
        else:
            b = x2
            x2 = x1
            f2 = f1
            x1 = b - tau * (b - a)
            f1 = custo_total(x1, preco_energia)
            avaliacoes += 1
        iteracoes += 1

    emin = (a + b) / 2.0
    custo_min = custo_total(emin, preco_energia)
    avaliacoes += 1

    situacao = "convergiu" if abs(b - a) <= tol else "limite de iteracoes"
    return emin, custo_min, iteracoes, avaliacoes, situacao


# ---------------------- Interpolacao quadratica -----------------------

def interpolacao_quadratica(a, b, tol, max_iter, preco_energia=pE):
    """
    Interpolacao parabolica com tres pontos ordenados.
    O ponto central e mantido como melhor ponto conhecido.
    """
    x1, x2, x3 = 0.04, 0.07, 0.11
    f1 = custo_total(x1, preco_energia)
    f2 = custo_total(x2, preco_energia)
    f3 = custo_total(x3, preco_energia)
    avaliacoes = 3
    iteracoes = 0
    x2_anterior = x2
    situacao = "convergiu"

    if not (a <= x1 < x2 < x3 <= b):
        return razao_aurea(a, b, tol, max_iter, preco_energia)[:4] + (
            "protecao: pontos iniciais fora do intervalo",)

    if not (f2 < f1 and f2 < f3):
        # Procura um trio inicial adequado usando amostras no intervalo.
        amostras = [a + i * (b - a) / 100.0 for i in range(101)]
        valores = [custo_total(x, preco_energia) for x in amostras]
        avaliacoes += len(amostras)
        j = min(range(1, len(amostras) - 1), key=lambda i: valores[i])
        x1, x2, x3 = amostras[j - 1], amostras[j], amostras[j + 1]
        f1, f2, f3 = valores[j - 1], valores[j], valores[j + 1]

    while (x3 - x1) >= tol and iteracoes < max_iter:
        iteracoes += 1
        d1 = (f2 - f1) / (x2 - x1)
        denominador = x3 - x1
        if abs(denominador) < 1.0e-15:
            situacao = "interrompido: intervalo degenerado"
            break

        A = ((f3 - f2) / (x3 - x2) - d1) / denominador
        B = d1 - A * (x1 + x2)

        # Protecoes numericas: se a parabola nao for convexa ou estiver mal
        # condicionada, utiliza-se uma etapa de razao aurea no intervalo atual.
        escala = max(1.0, abs(f1), abs(f2), abs(f3))
        if A <= 1.0e-14 * escala:
            ga = razao_aurea(x1, x3, tol, 1, preco_energia)
            xnovo = ga[0]
            situacao = "protecao: etapa de razao aurea (A <= 0 ou muito pequeno)"
        else:
            xnovo = -B / (2.0 * A)
            margem = 1.0e-10 * max(1.0, abs(x3 - x1))
            if not (x1 + margem < xnovo < x3 - margem) or min(
                abs(xnovo - x1), abs(xnovo - x2), abs(xnovo - x3)
            ) <= margem:
                ga = razao_aurea(x1, x3, tol, 1, preco_energia)
                xnovo = ga[0]
                situacao = "protecao: vertice fora/proximo de ponto existente"

        fnovo = custo_total(xnovo, preco_energia)
        avaliacoes += 1

        if xnovo < x2:
            if fnovo < f2:
                x3, f3 = x2, f2
                x2, f2 = xnovo, fnovo
            else:
                x1, f1 = xnovo, fnovo
        else:
            if fnovo < f2:
                x1, f1 = x2, f2
                x2, f2 = xnovo, fnovo
            else:
                x3, f3 = xnovo, fnovo

        if abs(x2 - x2_anterior) < tol and (x3 - x1) < 10.0 * tol:
            break
        x2_anterior = x2

    if iteracoes >= max_iter and (x3 - x1) >= tol:
        situacao = "limite de iteracoes"

    return x2, f2, iteracoes, avaliacoes, situacao


# -------------------------- Comparacao -------------------------------

print("\n\nComparacao dos metodos (tol = 1e-6 m):")
rg = razao_aurea(E_MIN, E_MAX, TOL, MAX_ITER)
iq = interpolacao_quadratica(E_MIN, E_MAX, TOL, MAX_ITER)

print("\nMetodo da razao aurea")
print(f"Espessura otima:       {rg[0]:.10f} m")
print(f"Custo minimo:          R$ {rg[1]:.6f}")
print(f"Iteracoes:             {rg[2]}")
print(f"Avaliacoes de C(e):    {rg[3]}")
print(f"Situacao:              {rg[4]}")

print("\nMetodo da interpolacao quadratica")
print(f"Espessura otima:       {iq[0]:.10f} m")
print(f"Custo minimo:          R$ {iq[1]:.6f}")
print(f"Iteracoes:             {iq[2]}")
print(f"Avaliacoes de C(e):    {iq[3]}")
print(f"Situacao:              {iq[4]}")

print("\nObservacao: o numero de avaliacoes mede quantas vezes o modelo")
print("fisico-economico precisou ser calculado; por isso, e uma medida")
print("direta do custo computacional da otimizacao.")


# --------------------- Investigacao parametrica ----------------------

print("\n\nEfeito do preco da energia:")
print(" pE (R$/kWh)    e_otima (m)       CE (R$)        CI (R$)       Ctotal (R$)")
precos = (0.35, 0.70, 1.05, 1.40)
resultados_preco = []

for preco in precos:
    e_otima, cmin, niter, neval, status = razao_aurea(
        E_MIN, E_MAX, TOL, MAX_ITER, preco
    )
    ce, ci, ct = custos(e_otima, preco)
    resultados_preco.append((preco, e_otima, ce, ci, ct))
    print(f"{preco:10.2f}   {e_otima:12.8f}   {ce:12.2f}   {ci:12.2f}   {ct:14.2f}")

print("\nTendencia fisica: quando a energia fica mais cara, reduzir a perda")
print("termica passa a valer mais economicamente; por isso, a espessura")
print("otima tende a aumentar, ate os limites fisicos do intervalo.")


# ----------------------- Raio critico ---------------------------------

raio_critico = k / h
print("\n\nVerificacao do raio critico:")
print(f"Raio critico rc = k/h = {raio_critico:.6f} m")
print(f"Raio externo sem isolamento r1 = {r1:.6f} m")
if raio_critico > r1:
    print("Como rc > r1, a adicao inicial de isolante pode aumentar a perda")
    print("de calor ate o raio externo atingir o raio critico.")
else:
    print("Como rc <= r1, a adicao de isolante diminui a perda de calor desde")
    print("o inicio, neste modelo.")


# ----------------------------- Grafico --------------------------------

try:
    import matplotlib.pyplot as plt

    espessuras = [i * 0.001 for i in range(121)]
    custos_grafico = [custo_total(e) for e in espessuras]

    plt.figure()
    plt.plot(espessuras, custos_grafico, label="Custo total")
    plt.axvline(rg[0], linestyle="--", label="Minimo - razao aurea")
    plt.xlabel("Espessura do isolamento e (m)")
    plt.ylabel("Custo total (R$)")
    plt.title("Custo total em funcao da espessura")
    plt.grid(True)
    plt.legend()
    plt.tight_layout()
    plt.savefig("grafico_custo_isolamento.png", dpi=150)
    print("\nGrafico salvo em grafico_custo_isolamento.png")

    plt.figure()
    plt.plot([r[0] for r in resultados_preco],
             [r[1] for r in resultados_preco], marker="o")
    plt.xlabel("Preco da energia (R$/kWh)")
    plt.ylabel("Espessura otima (m)")
    plt.title("Espessura otima em funcao do preco da energia")
    plt.grid(True)
    plt.tight_layout()
    plt.savefig("grafico_preco_energia.png", dpi=150)
    print("Grafico parametrico salvo em grafico_preco_energia.png")

except ImportError:
    print("\nMatplotlib nao esta instalado; os calculos foram executados")
    print("normalmente, mas os graficos nao foram gerados.")

print("\nFim da atividade 9.")
