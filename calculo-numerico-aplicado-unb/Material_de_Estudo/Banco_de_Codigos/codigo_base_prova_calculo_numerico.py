# ================================================================
# BANCO DE CODIGOS - PROVA DE CALCULO NUMERICO
# ================================================================
# Arquivo de consulta com metodos numericos comentados em portugues.
#
# Bibliotecas:
#   math  : funcoes matematicas (sqrt, exp, pi etc.);
#   cmath : operacoes com numeros complexos;
#   numpy : vetores, matrizes e operacoes numericas.
#
# Instalacao do NumPy, caso necessario:
#   pip install numpy
#
# COMO USAR NA PROVA:
#   1. Identifique o metodo pedido no enunciado.
#   2. Leia os requisitos e a explicacao da funcao.
#   3. Defina a funcao, matriz ou dados do problema.
#   4. Chame o metodo com os argumentos adequados.
#   5. Confira o resultado usando o residuo, o valor da funcao ou
#      uma verificacao matematica apropriada.
#
# ATENCAO:
#   * Os metodos iterativos podem nao convergir para todos os dados.
#   * tol e a tolerancia numerica; max_iter limita as iteracoes.
#   * Siga o metodo exigido pelo professor e as convencoes da disciplina.
# ================================================================

import math
import cmath
import numpy as np


# ================================================================
# 1. RAIZES DE EQUACOES: encontrar x tal que f(x) = 0
# ================================================================

def bissecao(f, a, b, tol=1e-8, max_iter=100):
    """
    Bissecao: divide repetidamente o intervalo ao meio.

    Requisitos: f continua em [a,b] e f(a)*f(b) < 0, salvo se uma
    extremidade ja for raiz.
    f: funcao; a,b: extremos; tol: tolerancia; max_iter: limite.
    Retorna (raiz aproximada, iteracoes).
    """
    fa, fb = f(a), f(b)
    if fa == 0:
        return a, 0
    if fb == 0:
        return b, 0
    if fa * fb > 0:
        raise ValueError("Bissecao exige troca de sinal entre a e b.")

    for it in range(1, max_iter + 1):
        m = (a + b) / 2
        fm = f(m)
        if abs(fm) < tol or (b - a) / 2 < tol:
            return m, it
        if fa * fm < 0:
            b, fb = m, fm
        else:
            a, fa = m, fm
    return (a + b) / 2, max_iter


def falsa_posicao(f, a, b, tol=1e-8, max_iter=100):
    """
    Falsa posicao: usa a intersecao com o eixo x da reta que liga
    (a,f(a)) a (b,f(b)). Requer troca de sinal no intervalo.
    Retorna (raiz aproximada, iteracoes).
    """
    fa, fb = f(a), f(b)
    if fa == 0:
        return a, 0
    if fb == 0:
        return b, 0
    if fa * fb > 0:
        raise ValueError("Falsa posicao exige troca de sinal entre a e b.")

    xr_ant = None
    for it in range(1, max_iter + 1):
        den = fb - fa
        if abs(den) < 1e-15:
            raise ZeroDivisionError("Denominador quase nulo.")
        xr = (a * fb - b * fa) / den
        fr = f(xr)
        if abs(fr) < tol or (xr_ant is not None and abs(xr - xr_ant) < tol):
            return xr, it
        if fa * fr < 0:
            b, fb = xr, fr
        else:
            a, fa = xr, fr
        xr_ant = xr
    return xr, max_iter


def newton_raphson(f, df, x0, tol=1e-8, max_iter=100):
    """
    Newton-Raphson: x_novo = x - f(x)/f'(x).
    f: funcao; df: derivada; x0: chute inicial.
    A derivada nao pode ser nula ou muito pequena.
    Retorna (raiz aproximada, iteracoes).
    """
    x = float(x0)
    for it in range(1, max_iter + 1):
        fx, dfx = f(x), df(x)
        if abs(dfx) < 1e-14:
            raise ZeroDivisionError("Derivada nula ou quase nula.")
        xn = x - fx / dfx
        if abs(xn - x) < tol or abs(f(xn)) < tol:
            return xn, it
        x = xn
    return x, max_iter


def secante(f, x0, x1, tol=1e-8, max_iter=100):
    """
    Secante: estima a derivada usando dois pontos.
    Nao precisa fornecer df(x), mas precisa de dois chutes iniciais.
    Retorna (raiz aproximada, iteracoes).
    """
    for it in range(1, max_iter + 1):
        f0, f1 = f(x0), f(x1)
        den = f1 - f0
        if abs(den) < 1e-14:
            raise ZeroDivisionError("Denominador quase nulo na secante.")
        x2 = x1 - f1 * (x1 - x0) / den
        if abs(x2 - x1) < tol or abs(f(x2)) < tol:
            return x2, it
        x0, x1 = x1, x2
    return x1, max_iter


# ================================================================
# 2. SISTEMAS LINEARES: resolver A*x = b
# ================================================================

def gauss_pivotamento(A, b, tol=1e-12):
    """
    Eliminacao de Gauss com pivotamento parcial.
    A: matriz quadrada; b: vetor de termos independentes.
    Zera os elementos abaixo dos pivos e depois faz substituicao
    regressiva. O pivotamento troca linhas para evitar pivos pequenos.
    Retorna o vetor solucao x.
    """
    A = np.array(A, dtype=float)
    b = np.array(b, dtype=float)
    n = len(b)
    if A.shape != (n, n):
        raise ValueError("A deve ser quadrada e compativel com b.")
    M = np.column_stack((A, b))  # matriz aumentada [A|b]

    for k in range(n):
        p = k + int(np.argmax(np.abs(M[k:, k])))
        M[[k, p]] = M[[p, k]]
        if abs(M[k, k]) < tol:
            raise ValueError("Pivo quase nulo: pode nao haver solucao unica.")
        for i in range(k + 1, n):
            fator = M[i, k] / M[k, k]
            M[i, k:] -= fator * M[k, k:]

    x = np.zeros(n)
    for i in range(n - 1, -1, -1):
        x[i] = (M[i, n] - np.dot(M[i, i+1:n], x[i+1:n])) / M[i, i]
    return x


def jacobi(A, b, x0=None, tol=1e-8, max_iter=1000):
    """
    Jacobi: calcula todos os novos valores usando apenas os valores
    da iteracao anterior. A convergencia depende do sistema; dominancia
    diagonal estrita e uma condicao suficiente comum.
    Retorna (x aproximado, iteracoes, convergiu).
    """
    A, b = np.array(A, float), np.array(b, float)
    n = len(b)
    if A.shape != (n, n):
        raise ValueError("A deve ser quadrada e compativel com b.")
    if np.any(np.abs(np.diag(A)) < 1e-14):
        raise ValueError("A diagonal nao pode conter zero.")
    x = np.zeros(n) if x0 is None else np.array(x0, float)

    for it in range(1, max_iter + 1):
        xn = np.zeros(n)
        for i in range(n):
            soma = sum(A[i, j] * x[j] for j in range(n) if j != i)
            xn[i] = (b[i] - soma) / A[i, i]
        erro = np.linalg.norm(xn - x, ord=np.inf)
        x = xn
        if erro < tol:
            return x, it, True
    return x, max_iter, False


def gauss_seidel(A, b, x0=None, tol=1e-8, max_iter=1000):
    """
    Gauss-Seidel: semelhante a Jacobi, mas aproveita imediatamente
    os valores novos calculados na iteracao atual.
    Retorna (x aproximado, iteracoes, convergiu).
    """
    A, b = np.array(A, float), np.array(b, float)
    n = len(b)
    if A.shape != (n, n):
        raise ValueError("A deve ser quadrada e compativel com b.")
    if np.any(np.abs(np.diag(A)) < 1e-14):
        raise ValueError("A diagonal nao pode conter zero.")
    x = np.zeros(n) if x0 is None else np.array(x0, float)

    for it in range(1, max_iter + 1):
        anterior = x.copy()
        for i in range(n):
            esquerda = sum(A[i, j] * x[j] for j in range(i))
            direita = sum(A[i, j] * anterior[j] for j in range(i + 1, n))
            x[i] = (b[i] - esquerda - direita) / A[i, i]
        if np.linalg.norm(x - anterior, ord=np.inf) < tol:
            return x, it, True
    return x, max_iter, False


def decomposicao_lu(A, b, tol=1e-12):
    """
    LU sem pivotamento: A = L*U; resolve L*y=b e depois U*x=y.
    Retorna (x, L, U). Se houver pivo nulo/pequeno, use Gauss com
    pivotamento, pois esta implementacao LU nao troca linhas.
    """
    A, b = np.array(A, float), np.array(b, float)
    n = len(b)
    if A.shape != (n, n):
        raise ValueError("A deve ser quadrada e compativel com b.")
    L, U = np.eye(n), A.copy()
    for k in range(n):
        if abs(U[k, k]) < tol:
            raise ValueError("Pivo nulo; LU sem pivotamento nao pode continuar.")
        for i in range(k + 1, n):
            L[i, k] = U[i, k] / U[k, k]
            U[i, k:] -= L[i, k] * U[k, k:]

    y = np.zeros(n)
    for i in range(n):
        y[i] = b[i] - np.dot(L[i, :i], y[:i])
    x = np.zeros(n)
    for i in range(n - 1, -1, -1):
        x[i] = (y[i] - np.dot(U[i, i+1:], x[i+1:])) / U[i, i]
    return x, L, U


def residuo_sistema(A, x, b):
    """Calcula r = b - A*x; residuo pequeno indica boa satisfacao do sistema."""
    return np.array(b, float) - np.array(A, float) @ np.array(x, float)


# ================================================================
# 3. MAXIMO/MINIMO DE UMA FUNCAO: BUSCA AUREA
# ================================================================

def busca_aurea(f, a, b, objetivo="max", tol=1e-8, max_iter=1000):
    """
    Busca aurea para funcao unimodal no intervalo [a,b].
    objetivo='max' procura maximo; objetivo='min' procura minimo.
    Nao usa derivada. Retorna (x_otimo, f(x_otimo), iteracoes).
    O intervalo deve conter o otimo e a funcao deve ser unimodal nele.
    """
    if objetivo not in ("max", "min"):
        raise ValueError("objetivo deve ser 'max' ou 'min'.")
    sinal = 1 if objetivo == "max" else -1

    def g(x):
        return sinal * f(x)

    r = (math.sqrt(5) - 1) / 2
    x1, x2 = b - r * (b - a), a + r * (b - a)
    g1, g2 = g(x1), g(x2)
    it = 0

    while b - a > tol and it < max_iter:
        it += 1
        if g1 < g2:
            a = x1
            x1, g1 = x2, g2
            x2 = a + r * (b - a)
            g2 = g(x2)
        else:
            b = x2
            x2, g2 = x1, g1
            x1 = b - r * (b - a)
            g1 = g(x1)

    xopt = (a + b) / 2
    return xopt, f(xopt), it


def maximo_por_amostragem(f, a, b, n=1001):
    """
    Avalia f em n pontos igualmente espacados e retorna o maior.
    Simples para estimativa/conferencia; a precisao depende de n e
    nao garante o maximo exato entre os pontos amostrados.
    """
    if n < 2:
        raise ValueError("n deve ser pelo menos 2.")
    xs = np.linspace(a, b, n)
    ys = np.array([f(x) for x in xs])
    i = int(np.argmax(ys))
    return xs[i], ys[i]


# ================================================================
# 4. NEWTON PARA SISTEMAS NAO LINEARES: F(x) = 0
# ================================================================

def newton_sistema(F, J, x0, tol=1e-8, max_iter=100):
    """
    Newton para sistemas:
        J(x_k)*delta = -F(x_k)
        x_(k+1) = x_k + delta
    F(x) retorna o vetor das equacoes; J(x), a matriz Jacobiana;
    x0 e o vetor de estimativas iniciais.
    Retorna (x aproximado, iteracoes, convergiu).
    """
    x = np.array(x0, float)
    for it in range(1, max_iter + 1):
        Fx = np.array(F(x), float)
        Jx = np.array(J(x), float)
        delta = gauss_pivotamento(Jx, -Fx)
        xn = x + delta
        if np.linalg.norm(delta, ord=np.inf) < tol:
            return xn, it, True
        x = xn
    return x, max_iter, False


# ================================================================
# 5. SISTEMAS TRIDIAGONAIS: ALGORITMO DE THOMAS
# ================================================================

def thomas(a, b, c, d):
    """
    Resolve sistema tridiagonal.
    a: diagonal inferior (a[0] ignorado);
    b: diagonal principal;
    c: diagonal superior (c[-1] ignorado);
    d: termos independentes.
    Todos os vetores devem ter o mesmo tamanho. Retorna x.
    """
    a, b, c, d = [np.array(v, float).copy() for v in (a, b, c, d)]
    n = len(b)
    if n == 0 or not (len(a) == len(c) == len(d) == n):
        raise ValueError("Vetores devem ter o mesmo tamanho nao nulo.")
    for i in range(1, n):
        if abs(b[i-1]) < 1e-14:
            raise ZeroDivisionError("Pivo nulo no algoritmo de Thomas.")
        m = a[i] / b[i-1]
        b[i] -= m * c[i-1]
        d[i] -= m * d[i-1]
    if abs(b[-1]) < 1e-14:
        raise ZeroDivisionError("Pivo final nulo no algoritmo de Thomas.")
    x = np.zeros(n)
    x[-1] = d[-1] / b[-1]
    for i in range(n-2, -1, -1):
        if abs(b[i]) < 1e-14:
            raise ZeroDivisionError("Pivo nulo na substituicao regressiva.")
        x[i] = (d[i] - c[i] * x[i+1]) / b[i]
    return x


# ================================================================
# 6. EQUACOES DIFERENCIAIS: RUNGE-KUTTA DE 4a ORDEM (RK4)
# ================================================================

def rk4(f, t0, y0, tf, h):
    """
    Aproxima a solucao de y'=f(t,y), y(t0)=y0, usando RK4.
    f: funcao da derivada; t0: inicio; y0: condicao inicial;
    tf: fim; h: passo maximo.
    y0 pode ser escalar ou vetor. Retorna (tempos, valores).
    """
    if h <= 0 or tf < t0:
        raise ValueError("Use h > 0 e tf >= t0.")
    t = float(t0)
    y = np.array(y0, float) if np.ndim(y0) > 0 else float(y0)
    tempos = [t]
    valores = [y.copy() if isinstance(y, np.ndarray) else y]

    while t < tf:
        passo = min(h, tf - t)
        k1 = np.asarray(f(t, y), float)
        k2 = np.asarray(f(t + passo/2, y + passo*k1/2), float)
        k3 = np.asarray(f(t + passo/2, y + passo*k2/2), float)
        k4 = np.asarray(f(t + passo, y + passo*k3), float)
        y = y + passo * (k1 + 2*k2 + 2*k3 + k4) / 6
        t += passo
        tempos.append(t)
        valores.append(y.copy() if isinstance(y, np.ndarray) else y)
    return np.array(tempos), np.array(valores)


# ================================================================
# 7. POLINOMIOS: AVALIACAO POR HORNER E METODO DE MULLER
# ================================================================

def avaliar_polinomio(coef, x):
    """
    Avalia polinomio por Horner. coeficientes em ordem decrescente:
    [a_n, a_(n-1), ..., a_1, a_0].
    """
    resultado = 0
    for a in coef:
        resultado = resultado * x + a
    return resultado


def muller(coef, x0, x1, x2, tol=1e-10, max_iter=100):
    """
    Muller usa tres estimativas iniciais e uma interpolacao quadratica.
    Pode retornar raiz complexa. coeficientes em ordem decrescente.
    Retorna (raiz aproximada, iteracoes).
    """
    x0, x1, x2 = complex(x0), complex(x1), complex(x2)
    for it in range(1, max_iter + 1):
        f0, f1, f2 = [avaliar_polinomio(coef, x) for x in (x0, x1, x2)]
        h1, h2 = x1 - x0, x2 - x1
        if min(abs(h1), abs(h2), abs(h1 + h2)) < 1e-14:
            raise ZeroDivisionError("Estimativas iniciais inadequadas em Muller.")
        d1, d2 = (f1-f0)/h1, (f2-f1)/h2
        d = (d2-d1)/(h2+h1)
        b = d2 + h2*d
        disc = cmath.sqrt(b*b - 4*f2*d)
        den1, den2 = b + disc, b - disc
        den = den1 if abs(den1) >= abs(den2) else den2
        if abs(den) < 1e-14:
            raise ZeroDivisionError("Denominador quase nulo em Muller.")
        dx = -2*f2/den
        x3 = x2 + dx
        if abs(dx) < tol or abs(avaliar_polinomio(coef, x3)) < tol:
            return x3, it
        x0, x1, x2 = x1, x2, x3
    return x2, max_iter


# ================================================================
# 8. POLINOMIOS: METODO DE BAIRSTOW (UM FATOR QUADRATICO)
# ================================================================

def bairstow_um_fator(coef, r0, s0, tol=1e-8, max_iter=100):
    """
    Busca um fator x^2 - r*x - s por Bairstow.
    coeficientes em ordem decrescente; r0,s0 sao chutes iniciais.
    Retorna (r, s, (raiz1, raiz2), iteracoes).
    Para polinomio de grau maior, aplica-se depois o procedimento ao
    polinomio reduzido. A convergencia depende dos chutes iniciais.
    """
    a = [float(v) for v in coef]
    n = len(a) - 1
    if n < 2 or abs(a[0]) < 1e-14:
        raise ValueError("Informe polinomio de grau >= 2 com coeficiente principal nao nulo.")
    if n == 2:
        r, s = -a[1]/a[0], -a[2]/a[0]
        disc = cmath.sqrt(r*r + 4*s)
        return r, s, ((r+disc)/2, (r-disc)/2), 0

    r, s = float(r0), float(s0)
    for it in range(1, max_iter + 1):
        b = [0.0] * (n+1)
        b[0], b[1] = a[0], a[1] + r*a[0]
        for i in range(2, n+1):
            b[i] = a[i] + r*b[i-1] + s*b[i-2]

        c = [0.0] * (n+1)
        c[0], c[1] = b[0], b[1] + r*b[0]
        for i in range(2, n+1):
            c[i] = b[i] + r*c[i-1] + s*c[i-2]

        R, S = b[n-1], b[n]
        j11, j12 = c[n-2], c[n-3]
        j21, j22 = c[n-1], c[n-2]
        det = j11*j22 - j12*j21
        if abs(det) < 1e-14:
            raise ZeroDivisionError("Sistema de correcao singular em Bairstow.")
        dr = (-R*j22 + j12*S) / det
        ds = (-j11*S + j21*R) / det
        r += dr
        s += ds
        if max(abs(dr), abs(ds), abs(R), abs(S)) < tol:
            break

    disc = cmath.sqrt(r*r + 4*s)
    return r, s, ((r+disc)/2, (r-disc)/2), it


# ================================================================
# 9. MODELO GERAL PARA ADAPTAR A UMA QUESTAO
# ================================================================

def modelo_de_questao():
    """
    Roteiro:
      1. Identifique os dados e o que o enunciado pede.
      2. Defina a funcao/equacoes/matriz.
      3. Escolha o metodo exigido.
      4. Informe chutes, intervalo, tolerancia e iteracoes, se necessario.
      5. Imprima e confira o resultado.
    """
    # Exemplo:
    # def f(x):
    #     return x**3 - 2*x - 5
    # raiz, it = bissecao(f, 2, 3, tol=1e-6)
    # print("Raiz:", raiz, "Iteracoes:", it)
    pass


# ================================================================
# 10. EXEMPLOS DE USO (descomente somente o que for utilizar)
# ================================================================

if __name__ == "__main__":
    print("Banco de codigos de Calculo Numerico carregado.")
    print("Descomente um exemplo e substitua os dados pelo enunciado.")

    # A) Bissecao
    # f = lambda x: x**3 - 2*x - 5
    # raiz, it = bissecao(f, 2, 3)
    # print(raiz, it, f(raiz))

    # B) Newton-Raphson
    # f = lambda x: x**3 - 2*x - 5
    # df = lambda x: 3*x**2 - 2
    # raiz, it = newton_raphson(f, df, 2)
    # print(raiz, it)

    # C) Sistema linear por Gauss
    # A = [[2, 1], [1, 3]]
    # b = [5, 6]
    # x = gauss_pivotamento(A, b)
    # print("x =", x, "residuo =", residuo_sistema(A, x, b))

    # D) Jacobi ou Gauss-Seidel
    # A = [[4, 1], [1, 3]]
    # b = [1, 2]
    # x, it, convergiu = gauss_seidel(A, b)
    # print(x, it, convergiu)

    # E) Maximo por busca aurea
    # f = lambda x: -(x - 3)**2 + 10
    # xopt, fopt, it = busca_aurea(f, 0, 5, objetivo="max")
    # print("x otimo =", xopt, "maximo =", fopt, "iteracoes =", it)

    # F) Minimo por busca aurea
    # f = lambda x: (x - 4)**2 + 3
    # xopt, fopt, it = busca_aurea(f, 0, 8, objetivo="min")
    # print("x otimo =", xopt, "minimo =", fopt, "iteracoes =", it)

    # G) Sistema tridiagonal por Thomas
    # a, b, c, d = [0, -1, -1], [2, 2, 2], [-1, -1, 0], [1, 0, 1]
    # print(thomas(a, b, c, d))

    # H) RK4 para y'=-2y, y(0)=1
    # f = lambda t, y: -2*y
    # t, y = rk4(f, 0, 1, 2, 0.1)
    # print("y aproximado em t=2:", y[-1])

    # I) Muller para x^3 - x - 1
    # raiz, it = muller([1, 0, -1, -1], 1, 1.5, 2)
    # print(raiz, it)

    # J) Bairstow: exemplo de polinomio cubico
    # r, s, raizes, it = bairstow_um_fator([1, 0, -1, -1], 1, 0)
    # print(r, s, raizes, it)
