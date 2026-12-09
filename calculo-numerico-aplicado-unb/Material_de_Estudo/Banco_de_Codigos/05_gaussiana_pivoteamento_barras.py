"""
ATIVIDADE: eliminação gaussiana com pivoteamento parcial para estrutura de barras.
PROBLEMA: resolver A*F=b; pivoteamento reduz risco de dividir por pivôs muito pequenos.
FUNÇÕES:
- gauss_pivoteamento(A,b): seleciona, na coluna k, a linha com maior |A[i,k]|.
- abs() e argmax(): localizam o maior pivô; troca de linhas não muda o sistema físico.
- np.linalg.cond(A): estima o condicionamento da matriz.
- np.linalg.norm(): calcula norma infinita para comparar perturbações.
"""
import numpy as np
from math import sin, cos, radians

def gauss_pivoteamento(A,b):
    A=np.array(A,dtype=float).copy()
    b=np.array(b,dtype=float).copy()
    n=len(b)
    for k in range(n-1):
        p=k+np.argmax(np.abs(A[k:,k])) # linha com maior pivô em módulo
        A[[k,p]]=A[[p,k]]
        b[[k,p]]=b[[p,k]]
        if abs(A[k,k])<1e-14:
            raise ValueError("Matriz singular ou pivô muito pequeno.")
        for i in range(k+1,n):
            m=A[i,k]/A[k,k]
            A[i,k:]-=m*A[k,k:]
            b[i]-=m*b[k]
    x=np.zeros(n)
    for i in range(n-1,-1,-1):
        if abs(A[i,i])<1e-14: raise ValueError("Matriz singular.")
        x[i]=(b[i]-A[i,i+1:]@x[i+1:])/A[i,i]
    return x

def matriz_barras(theta1,theta2):
    t1,t2=radians(theta1),radians(theta2)
    return np.array([[sin(t1),sin(t2)],[cos(t1),cos(t2)]],float)

if __name__=="__main__":
    Fref=np.array([100.0,-80.0])
    for nome,t1,t2 in [("A",15,65),("B",10,10.1),("C",0.01,0.02)]:
        A=matriz_barras(t1,t2)
        b=A@Fref
        sol=gauss_pivoteamento(A,b)
        print(nome,"det=",np.linalg.det(A),"condição=",np.linalg.cond(A))
        print("forças=",sol,"resíduo=",np.linalg.norm(A@sol-b,np.inf))
        bp=b.copy(); bp[1]+=0.01
        sol_pert=gauss_pivoteamento(A,bp)
        print("mudança com perturbação de 0,01 N:",sol_pert-sol)
