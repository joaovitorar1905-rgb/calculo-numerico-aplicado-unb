"""
ATIVIDADE: eliminação gaussiana ingênua em rede de cinco reatores.
PROBLEMA: resolver A*c=b para obter concentrações c1,...,c5 em regime permanente.
MÉTODO: eliminação para triangularizar A; substituição retroativa para resolver.
FUNÇÕES:
- gaussiana(A,b): copia os dados, elimina abaixo dos pivôs e resolve de baixo para cima.
- abs(pivo)<1e-12: detecta pivô nulo/quase nulo; não faz pivoteamento, como pedido.
- np.array(): cria matrizes/vetores numéricos.
"""
import numpy as np

def gaussiana(A, b):
    A = np.array(A, dtype=float).copy()
    b = np.array(b, dtype=float).copy()
    n = len(b)
    for k in range(n-1):                 # coluna/pivô atual
        if abs(A[k,k]) < 1e-12:
            raise ValueError(f"Pivô nulo ou pequeno na posição {k},{k}.")
        for i in range(k+1,n):           # linha abaixo do pivô
            m = A[i,k]/A[k,k]            # multiplicador da linha
            A[i,k:] -= m*A[k,k:]         # zera elemento abaixo do pivô
            b[i] -= m*b[k]
    if abs(A[-1,-1]) < 1e-12:
        raise ValueError("Último pivô nulo ou pequeno.")
    x = np.zeros(n)
    for i in range(n-1,-1,-1):            # substituição retroativa
        x[i] = (b[i]-np.dot(A[i,i+1:],x[i+1:]))/A[i,i]
    return x

if __name__ == "__main__":
    Q01,c01,Q03,c03 = 5,10,8,20
    Q12,Q15,Q23,Q24,Q25,Q31,Q34,Q44,Q54,Q55 = 3,3,1,1,1,1,8,11,2,2
    A = [[Q12+Q15,0,-Q31,0,0],
         [-Q12,Q23+Q24+Q25,0,0,0],
         [0,-Q23,Q31+Q34,0,0],
         [0,-Q24,-Q34,Q44,-Q54],
         [-Q15,-Q25,0,0,Q54+Q55]]
    b = [Q01*c01,0,Q03*c03,0,0]
    c = gaussiana(A,b)
    print("Concentrações:", c)
    print("Resíduo A*c-b:", np.array(A)@c-np.array(b))
