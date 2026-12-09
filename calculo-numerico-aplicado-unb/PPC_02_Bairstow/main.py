# ============================================================
# PPC2 - Método de Bairstow
# Cálculo Numérico Aplicado
# ============================================================

import cmath
import matplotlib.pyplot as plt


# ------------------------------------------------------------
# FUNÇÃO DO MÉTODO DE BAIRSTOW
# ------------------------------------------------------------

def bairstow(coef, r, s, tol=0.000001, max_it=100):

    # Faz uma cópia dos coeficientes
    a = coef[:]

    # Lista para guardar as raízes
    raizes = []

    # Contador de iterações
    total_it = 0

    # O processo continua enquanto o polinômio tiver
    # grau maior que 2
    while len(a) > 3:

        n = len(a) - 1
        convergiu = False

        # Processo iterativo
        for it in range(max_it):

            # Vetores auxiliares
            b = [0] * len(a)
            c = [0] * len(a)

            # Calcula os valores de b
            b[0] = a[0]
            b[1] = a[1] + r * b[0]

            for i in range(2, len(a)):
                b[i] = a[i] + r * b[i - 1] + s * b[i - 2]

            # Calcula os valores de c
            c[0] = b[0]
            c[1] = b[1] + r * c[0]

            for i in range(2, len(a)):
                c[i] = b[i - 1] + r * c[i - 1] + s * c[i - 2]

            # Determinante utilizado no cálculo das correções
            determinante = (
                c[n - 2] ** 2
                - c[n - 1] * c[n - 3]
            )

            # Evita divisão por valores muito próximos de zero
            if abs(determinante) < 0.000000000001:
                break

            # Correções de r e s
            dr = (
                -b[n - 1] * c[n - 2]
                + b[n] * c[n - 3]
            ) / determinante

            ds = (
                -c[n - 2] * b[n]
                + c[n - 1] * b[n - 1]
            ) / determinante

            # Atualiza r e s
            r = r + dr
            s = s + ds

            total_it = total_it + 1

            # Verifica se houve convergência
            if (
                abs(dr) < tol
                and abs(ds) < tol
                and abs(b[n - 1]) < tol
                and abs(b[n]) < tol
            ):

                convergiu = True
                break

        # Caso não tenha convergido
        if not convergiu:
            return None, total_it

        # Calcula as duas raízes do fator quadrático
        delta = cmath.sqrt(r ** 2 + 4 * s)

        raiz1 = (r + delta) / 2
        raiz2 = (r - delta) / 2

        raizes.append(raiz1)
        raizes.append(raiz2)

        # Reduz o grau do polinômio
        a = b[:n - 1]

    # --------------------------------------------------------
    # CASO RESTE UM POLINÔMIO DE SEGUNDO GRAU
    # --------------------------------------------------------

    if len(a) == 3:

        A = a[0]
        B = a[1]
        C = a[2]

        delta = cmath.sqrt(B ** 2 - 4 * A * C)

        raiz1 = (-B + delta) / (2 * A)
        raiz2 = (-B - delta) / (2 * A)

        raizes.append(raiz1)
        raizes.append(raiz2)

    return raizes, total_it


# ------------------------------------------------------------
# FUNÇÃO PARA MOSTRAR AS RAÍZES
# ------------------------------------------------------------

def mostrar_raizes(raizes):

    if raizes is None:

        print("O método não convergiu.")

        return

    print("\nRaízes encontradas:")

    for i in range(len(raizes)):

        print(
            "Raiz",
            i + 1,
            "=",
            raizes[i]
        )


# ============================================================
# 1 - POLINÔMIO DE TESTE DE 7º GRAU
# ============================================================

print("\n==========================================")
print("1 - VALIDAÇÃO DO MÉTODO")
print("==========================================")

# Polinômio:
#
# P(x) = x^7 - 4x^6 + x^5 + 2x^4
#        + 23x^3 + 12x^2 - 185x + 150

polinomio_teste = [
    1, -4, 1, 2,
    23, 12, -185, 150
]

# Raízes conhecidas:
#
# 1
# -2
# 3
# -1 + 2i
# -1 - 2i
# 2 + i
# 2 - i

r = -5
s = -5

raizes, iteracoes = bairstow(
    polinomio_teste,
    r,
    s
)

mostrar_raizes(raizes)

print("\nNúmero de iterações:", iteracoes)


# ============================================================
# 2 - TESTE DE DIFERENTES VALORES INICIAIS
# ============================================================

print("\n==========================================")
print("2 - TESTE DOS VALORES INICIAIS")
print("==========================================")

chutes = [
    (0, 0),
    (1, 0),
    (-1, 0),
    (2, 2),
    (-2, -2),
    (5, 5),
    (-5, -5),
    (10, -10)
]

for r, s in chutes:

    raizes, iteracoes = bairstow(
        polinomio_teste,
        r,
        s
    )

    if raizes is None:

        print(
            "r =", r,
            "s =", s,
            "-> não convergiu"
        )

    else:

        print(
            "r =", r,
            "s =", s,
            "->",
            iteracoes,
            "iterações"
        )


# ============================================================
# 3 - POLINÔMIO DA APC2
# ============================================================

print("\n==========================================")
print("3 - POLINÔMIO DA APC2")
print("==========================================")

# P(lambda) =
#
# 2 lambda^4 + 10 lambda^3
# + 58 lambda^2 + 80 lambda + 200

polinomio_apc2 = [
    2, 10, 58, 80, 200
]

# Valores iniciais
r = 0
s = 0

raizes, iteracoes = bairstow(
    polinomio_apc2,
    r,
    s
)

mostrar_raizes(raizes)

print("\nNúmero de iterações:", iteracoes)


# ============================================================
# 4 - ANÁLISE DA ESTABILIDADE
# ============================================================

print("\n==========================================")
print("4 - ANÁLISE DOS RESULTADOS")
print("==========================================")

if raizes is not None:

    for raiz in raizes:

        if raiz.real < 0:

            print(
                raiz,
                "-> parte real negativa"
            )

        elif raiz.real > 0:

            print(
                raiz,
                "-> parte real positiva"
            )

        else:

            print(
                raiz,
                "-> parte real aproximadamente zero"
            )


# ============================================================
# 5 - MAPA DE CONVERGÊNCIA
# ============================================================

print("\n==========================================")
print("5 - MAPA DE CONVERGÊNCIA")
print("==========================================")

valores_r = []
valores_s = []
iteracoes_mapa = []

# Testa vários valores iniciais de r e s
for r in range(-10, 11):

    for s in range(-10, 11):

        raizes, iteracoes = bairstow(
            polinomio_teste,
            r,
            s
        )

        # Guarda somente os casos que convergiram
        if raizes is not None:

            valores_r.append(r)
            valores_s.append(s)
            iteracoes_mapa.append(iteracoes)


# Gráfico do mapa de convergência
plt.scatter(
    valores_r,
    valores_s,
    c=iteracoes_mapa
)

plt.colorbar(
    label="Número de iterações"
)

plt.xlabel("r inicial")
plt.ylabel("s inicial")

plt.title(
    "Mapa de Convergência do Método de Bairstow"
)

plt.show()


# ============================================================
# 6 - FRACTAL DE BAIRSTOW
# ============================================================

print("\n==========================================")
print("6 - FRACTAL DE BAIRSTOW")
print("==========================================")

# ------------------------------------------------------------
# POLINÔMIO USADO PARA CONSTRUIR O FRACTAL
# ------------------------------------------------------------

# P(x) = (x² - 1)(x² - 4)(x² - 9)
#
# Portanto:
#
# P(x) = x^6 - 14x^4 + 49x^2 - 36
#
# As raízes são:
#
# 1, -1, 2, -2, 3 e -3

polinomio_fractal = [
    1, 0, -14, 0, 49, 0, -36
]


# ------------------------------------------------------------
# FUNÇÃO PARA IDENTIFICAR QUAL PAR DE RAÍZES FOI ENCONTRADO
# ------------------------------------------------------------

def identificar_par(raizes):

    # Se o método não convergiu
    if raizes is None:
        return 0

    # Pegamos as duas primeiras raízes encontradas
    raiz1 = raizes[0]
    raiz2 = raizes[1]

    # Comparamos com os três pares conhecidos

    erro_1 = min(
        abs(raiz1 - 1) + abs(raiz2 + 1),
        abs(raiz1 + 1) + abs(raiz2 - 1)
    )

    erro_2 = min(
        abs(raiz1 - 2) + abs(raiz2 + 2),
        abs(raiz1 + 2) + abs(raiz2 - 2)
    )

    erro_3 = min(
        abs(raiz1 - 3) + abs(raiz2 + 3),
        abs(raiz1 + 3) + abs(raiz2 - 3)
    )

    # Descobre qual erro é o menor

    menor_erro = min(
        erro_1,
        erro_2,
        erro_3
    )

    if menor_erro == erro_1:
        return 1

    elif menor_erro == erro_2:
        return 2

    else:
        return 3


# ------------------------------------------------------------
# CONFIGURAÇÃO DO FRACTAL
# ------------------------------------------------------------

pontos = 300

r_min = -10
r_max = 10

s_min = -10
s_max = 10


# Matriz que armazenará os resultados

fractal = []


# ------------------------------------------------------------
# TESTE DE TODOS OS VALORES DE r0 E s0
# ------------------------------------------------------------

for i in range(pontos):

    linha = []

    # Valor inicial de r

    r0 = (
        r_min
        + (r_max - r_min)
        * i / (pontos - 1)
    )

    for j in range(pontos):

        # Valor inicial de s

        s0 = (
            s_min
            + (s_max - s_min)
            * j / (pontos - 1)
        )

        # Executa o método de Bairstow

        raizes, iteracoes = bairstow(
            polinomio_fractal,
            r0,
            s0,
            max_it=100
        )

        # Identifica qual par de raízes foi encontrado

        resultado = identificar_par(raizes)

        linha.append(resultado)

    fractal.append(linha)


# ------------------------------------------------------------
# GRÁFICO DO FRACTAL
# ------------------------------------------------------------

plt.figure(figsize=(8, 7))

plt.imshow(
    fractal,
    extent=[
        r_min,
        r_max,
        s_min,
        s_max
    ],
    origin="lower",
    aspect="auto",
    interpolation="nearest"
)

plt.xlabel("r₀")
plt.ylabel("s₀")

plt.title(
    "Fractal de Bairstow"
)

plt.colorbar(
    label="Par de raízes encontrado"
)

plt.show()