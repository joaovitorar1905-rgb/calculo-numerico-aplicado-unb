"""
ATIVIDADE: Bisseção e Falsa Posição — profundidade normal em canal retangular
PROBLEMA: encontrar H > 0 que satisfaça a equação de Manning para escoamento uniforme.
MODELO: Q = (1/n) B H (BH/(B+2H))^(2/3) sqrt(S); resolver f(H)=0.
FUNÇÕES:
- f(H): calcula a diferença entre vazão calculada e vazão conhecida.
- bissecao(...): usa o ponto médio do intervalo.
- falsa_posicao(...): usa a interseção da reta entre (a,f(a)) e (b,f(b)).
- abs(): valor absoluto; max_iter evita laço infinito.
DICA: ambos exigem f(a)*f(b)<0, isto é, mudança de sinal no intervalo.
"""
import math

Q, B, n_manning, S = 5.0, 20.0, 0.03, 0.0002  # dados do enunciado

def f(H):
    if H <= 0:
        raise ValueError("A profundidade H deve ser positiva.")
    A = B * H
    Rh = A / (B + 2 * H)  # raio hidráulico: área/perímetro molhado
    Qcalc = (1 / n_manning) * A * Rh**(2/3) * math.sqrt(S)
    return Qcalc - Q

def bissecao(a, b, tol=1e-6, max_iter=200):
    if f(a) * f(b) >= 0:
        raise ValueError("Escolha a e b com f(a)*f(b) < 0.")
    for k in range(1, max_iter + 1):
        m = (a + b) / 2
        print(k, a, b, m, f(m))
        if abs(f(m)) < tol:
            return m, k
        if f(a) * f(m) < 0:
            b = m
        else:
            a = m
    raise RuntimeError("Bisseção não convergiu.")

def falsa_posicao(a, b, tol=1e-6, max_iter=200):
    if f(a) * f(b) >= 0:
        raise ValueError("Escolha a e b com f(a)*f(b) < 0.")
    for k in range(1, max_iter + 1):
        fa, fb = f(a), f(b)
        x = (a * fb - b * fa) / (fb - fa)
        print(k, a, b, x, f(x))
        if abs(f(x)) < tol:
            return x, k
        if fa * f(x) < 0:
            b = x
        else:
            a = x
    raise RuntimeError("Falsa posição não convergiu.")

if __name__ == "__main__":
    a, b = 0.5, 1.0  # intervalo inicial do enunciado
    hb, ib = bissecao(a, b)
    hf, jf = falsa_posicao(a, b)
    print(f"\nBisseção: H={hb:.8f} m ({ib} iterações)")
    print(f"Falsa posição: H={hf:.8f} m ({jf} iterações)")
    print(f"Velocidade média Q/(B*H), bisseção: {Q/(B*hb):.6f} m/s")
