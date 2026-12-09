A= [
    [6,0,-1,0,0],
    [-3,3,0,0,0],
    [0,-1,9,0,0],
    [0,-1,-8,11,-2],
    [-3,-1,0,0,4]
]
C=[0,0,0,0,0]
B=[50,0,160,0,0]

n=5

for k in range(0, len(A)-1):

    for i in range(k + 1, len(A)):

        fator = A[i][k] / A[k][k]

        for j in range(k + 1, len(A)):
            A[i][j] = A[i][j] - fator * A[k][j]

        B[i] = B[i] - fator * B[k]
        A[i][k] = 0.0
print (*A, sep='\n')
print (*B, sep='\n')

C[n-1]= B[n-1]/A[n-1][n-1]
for i in n-1,0,-1:
    soma = B[i]
    for j in i,n-1:
        soma= soma -A[i][j]*C[j]
    C[i-1]=soma / A[i][i]

print(C)