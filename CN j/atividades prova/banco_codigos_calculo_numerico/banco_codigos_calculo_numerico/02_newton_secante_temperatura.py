"""
ATIVIDADE: Newton-Raphson e Secante — equilíbrio térmico de uma superfície.
PROBLEMA: resolver f(T)=0 para o balanço entre potência recebida e perdas por
convecção e radiação.
f(T)=h*A*(T-Tinf)+eps*sigma*A*(T**4-Tinf**4)-P.
FUNÇÕES:
- f(T): resíduo do balanço de energia.
- df(T): derivada analítica, usada por Newton.
- newton(T0): atualiza T <- T-f(T)/f'(T).
- secante(T0,T1): aproxima a derivada com duas estimativas, sem derivada explícita.
- abs(): erro absoluto; range(): limita o número de iterações.
"""
A, h, eps, Tinf, P, sigma = 0.01, 10.0, 0.8, 300.0, 20.0, 5.67e-8

def f(T):
    return h*A*(T-Tinf) + eps*sigma*A*(T**4-Tinf**4) - P

def df(T):
    return h*A + 4*eps*sigma*A*T**3

def newton(T0=350.0, tol=1e-6, max_iter=100):
    T = T0
    for k in range(1, max_iter+1):
        derivada = df(T)
        if abs(derivada) < 1e-14:
            raise ZeroDivisionError("Derivada muito próxima de zero.")
        Tnovo = T - f(T)/derivada
        erro = abs(Tnovo-T)
        print(f"Newton {k}: T={Tnovo:.8f}, f(T)={f(Tnovo):.3e}, erro={erro:.3e}")
        if erro < tol:
            return Tnovo, k
        T = Tnovo
    raise RuntimeError("Newton não convergiu.")

def secante(T0=300.0, T1=350.0, tol=1e-6, max_iter=100):
    for k in range(1, max_iter+1):
        f0, f1 = f(T0), f(T1)
        if abs(f1-f0) < 1e-14:
            raise ZeroDivisionError("Denominador da secante próximo de zero.")
        T2 = T1 - f1*(T1-T0)/(f1-f0)
        erro = abs(T2-T1)
        print(f"Secante {k}: T={T2:.8f}, f(T)={f(T2):.3e}, erro={erro:.3e}")
        if erro < tol:
            return T2, k
        T0, T1 = T1, T2
    raise RuntimeError("Secante não convergiu.")

if __name__ == "__main__":
    print("Resultado Newton:", newton())
    print("Resultado Secante:", secante())
