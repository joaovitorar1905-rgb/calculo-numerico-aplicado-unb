"""
ATIVIDADE: matriz de flexibilidade C=K^-1 por decomposição LU.
PROBLEMA: uma estrutura de molas satisfaz K*u=F; C converte forças em deslocamentos.
FUNÇÕES:
- np.linalg.solve(): resolve K*x=b sem calcular inversa diretamente.
- Para construir C, resolve K*c_j=e_j para cada coluna da identidade.
- np.eye(): cria a matriz identidade.
- np.allclose(K@C,I): verifica numericamente que K*C é aproximadamente I.
OBSERVAÇÃO: solve usa rotinas numéricas robustas; a ideia equivale a obter as colunas
da inversa resolvendo sistemas lineares, evitando inverter por fórmula manual.
"""
import numpy as np

k0,k1,k2=1000.0,500.0,1000.0
K=np.array([[k0+k1,-k1],[-k1,k1+k2]])
I=np.eye(2)
C=np.column_stack([np.linalg.solve(K,I[:,j]) for j in range(2)])
print("Matriz de rigidez K (N/m):\n",K)
print("Matriz de flexibilidade C (m/N):\n",C)
print("K*C =\n",K@C)
print("Verificação identidade:",np.allclose(K@C,I))
for F in (np.array([1.0,0.0]),np.array([0.0,1.0])):
    print("Forças",F,"-> deslocamentos",C@F)
