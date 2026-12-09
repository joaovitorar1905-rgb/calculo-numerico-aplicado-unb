"""
ATIVIDADE: Newton-Raphson para sistema não linear — vazões em dois ramos.
INCÓGNITAS: Q1 e Q2. Equações: Q1+Q2-Qtotal=0 e perda_carga1-perda_carga2=0.
A perda em cada ramo é (f*L/D + K)*U²/(2g), com U=4Q/(pi*D²).
FUNÇÕES:
- perdas(Q,...): calcula a perda de carga do ramo.
- F(x): devolve as duas equações residuais.
- jacobiano(x): matriz das derivadas parciais analíticas.
- newton_sistema(): resolve J*delta=-F usando numpy.linalg.solve.
- np.linalg.norm(): mede o tamanho do resíduo/correção.
"""
import numpy as np
from math import pi

Qtotal, g = 0.050, 9.81
L1, D1, f1, K1 = 30.0, 0.10, 0.020, 1.5
L2, D2, f2, K2, Kv = 20.0, 0.08, 0.022, 1.0, 8.0

def perdas(Q, L, D, fator, K):
    U = 4*Q/(pi*D**2)
    return (fator*L/D + K)*U**2/(2*g)

def F(x):
    q1, q2 = x
    return np.array([q1+q2-Qtotal,
                     perdas(q1,L1,D1,f1,K1)-perdas(q2,L2,D2,f2,K2+Kv)])

def jacobiano(x):
    q1, q2 = x
    c1 = (f1*L1/D1+K1)*(4/(pi*D1**2))**2/g
    c2 = (f2*L2/D2+K2+Kv)*(4/(pi*D2**2))**2/g
    return np.array([[1.0, 1.0], [2*c1*q1, -2*c2*q2]])

def newton_sistema(x0=(0.025,0.025), tol=1e-10, max_iter=50):
    x = np.array(x0, dtype=float)
    for k in range(1, max_iter+1):
        delta = np.linalg.solve(jacobiano(x), -F(x))
        x = x + delta
        print(f"{k}: Q1={x[0]:.8f}, Q2={x[1]:.8f}, resíduo={np.linalg.norm(F(x)):.3e}")
        if np.linalg.norm(delta, ord=np.inf) < tol:
            return x
        if min(x) < 0:
            raise ValueError("Iteração produziu vazão negativa; tente outra estimativa inicial.")
    raise RuntimeError("Newton não convergiu.")

if __name__ == "__main__":
    sol = newton_sistema()
    print("Q1, Q2 =", sol, "m³/s")
    print("Conferência Q1+Q2 =", sum(sol))
