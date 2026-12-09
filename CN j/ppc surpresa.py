import numpy as np

tol=1e-5
max_iter=100000
valor_grande=1
n=20
T= np.full((n+2,n+2), 20.0)
T[-1][1:-1] = 100.0


#def T(i,j): (T(i-1,j)+T(i+1,j)+T(i,j-1)+T(i,j+1))/4


for linha in T:
    print("matriz original",linha)



iter=0
erro=valor_grande

while erro> tol and iter < max_iter:
    erro=0.0


    for j in range(1,n+1):
        for i in range(1,n+1):
            antigo=T[i][j]

            T[i][j]= (T[i-1][j]+T[i+1][j]+T[i][j-1]+T[i][j+1])/4
            diferença = abs(T[i][j]-antigo)
            erro = max(erro,diferença)
            
    iter=iter+1

for linha in T: 
    print("matriz nova",linha)

print("iterações",iter) 
print("erro",erro)
print("temperatura central",T[3][3])

with open("resultado.txt", "w") as arquivo:
    arquivo.write("Matriz de temperatura final:\n")
    for linha in T:
        arquivo.write(" ".join(f"{valor:.2f}" for valor in linha) + "\n")
    arquivo.write(f"\nNúmero de iterações: {iter}\n")
    arquivo.write(f"\nErro final: {erro}\n")
    arquivo.write(f"\nTemperatura do nó central: {T[n//2][n//2]}\n")


# 5. QUESTÕES RÁPIDAS (Respondidas em comentários)
# ==============================================================================
# a) Por que as temperaturas das bordas não são atualizadas?
# Resposta: Porque elas representam as condições de contorno do problema físico.
# Suas temperaturas são fixas e conhecidas (são mantidas constantes por fontes externas).
#
# b) O que diferencia a atualização de Gauss-Seidel da de Jacobi?
# Resposta: No método de Gauss-Seidel, os valores atualizados dos nós nesta iteração
# são usados imediatamente no cálculo dos nós seguintes da mesma iteração. No método
# de Jacobi, a iteração inteira usa apenas os valores da iteração anterior.
#
# c) Como o número de iterações muda quando a malha é refinada?
# Resposta: Quando a malha é refinada (n aumenta), o número de iterações necessárias
# para a convergência aumenta consideravelmente, pois o calor precisa "viajar" por
# mais nós para estabilizar.