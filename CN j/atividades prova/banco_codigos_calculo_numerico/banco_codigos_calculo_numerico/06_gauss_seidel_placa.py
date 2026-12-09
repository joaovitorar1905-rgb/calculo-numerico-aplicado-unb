"""
ATIVIDADE: Gauss-Seidel para condução de calor em placa quadrada.
PROBLEMA: resolver a equação de Laplace nos nós internos; cada nó é a média dos
quatro vizinhos. Borda inferior = 100 °C; demais bordas = 20 °C.
FUNÇÕES:
- np.full(): inicializa a matriz com 20.
- max(): guarda a maior mudança de temperatura da iteração.
- abs(): calcula a diferença entre valor novo e antigo.
- range(): percorre nós internos; atualizações são usadas imediatamente (Gauss-Seidel).
"""
import numpy as np

def gauss_seidel(n=5, tol=1e-6, max_iter=10000):
    T=np.full((n+2,n+2),20.0)
    T[1:n+1,0]=100.0             # borda inferior; índices Python começam em zero
    for it in range(1,max_iter+1):
        erro=0.0
        for j in range(1,n+1):
            for i in range(1,n+1):
                antigo=T[i,j]
                T[i,j]=(T[i-1,j]+T[i+1,j]+T[i,j-1]+T[i,j+1])/4
                erro=max(erro,abs(T[i,j]-antigo))
        if erro<tol:
            return T,it,erro
    raise RuntimeError("Gauss-Seidel não convergiu.")

if __name__=="__main__":
    T,it,erro=gauss_seidel()
    print(f"Convergiu em {it} iterações; erro={erro:.3e} °C")
    print("Matriz de temperaturas (°C):\n",T)
