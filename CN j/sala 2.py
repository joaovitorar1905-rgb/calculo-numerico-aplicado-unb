# definição das variaveis 
A=0.01
h= 10
e= 0.8
t_inf= 300
P=20
cte=5.67e-8
tol= 1e-6


max_iter= 100

def F(t):
    pot= h*A*(t-t_inf)+e*cte*A*(t**4-t_inf**4)-P
    return pot
def Fl(t):
    potl= h*A+4*e*cte*A*t**3
    return potl
t=350




for k in range(max_iter):
    t_n= t-F(t)/Fl(t)
    erro=abs(t_n-t)

    if erro < tol:
        t=t_n
        break
    t= t_n
print("temp de equilibrio", t, "K")
print("numero de iteraçoes", k+1)
print("Erro", erro)
print("F(Tk)",F(t))



# secante
print("metodo da secante")

t_ant=350
t_atu=500

for k in range(max_iter):
    t_n= t_atu-F(t_atu)*(t_atu-t_ant)/ (F(t_atu)-F(t_ant))
    erro=abs(t_n-t_atu)

    if erro < tol:
        t_atu=t_n
        break
    t_ant=t_atu
    t_atu=t_n

print("temp de equilibrio", t_atu,"K")
print("numero de iteraçoes", k+1)
print("Erro", erro)
print("F(Tk)",F(t))