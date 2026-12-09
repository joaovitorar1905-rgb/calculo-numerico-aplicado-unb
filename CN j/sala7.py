import sympy as sp
import math

# Dados 
r1= 0.04
L=20
Ti=180
T_inf= 40
k= 0.045
h= 12
t= 30000
pe= 0.70
ci=9000
print("insira o comprimento")
e = input()
e=float(e)


# 1. Define a incógnita simbólica 'x'
#e = sp.Symbol('e')

# 2. Cria uma inequação ou intervalo (ex: x entre 1 e 5)
# Isso diz matematicamente que 1 <= x <= 5
#intervalo = (e >= 0) & (e <= 0.12)

r2= r1 + e
# Resistencias termicas
def R_cond(e):
    return (math.log((r1+e)/r1))/(2*math.pi*k)
def R_conv(e):
    return (1/(2*math.pi*h*(r1+e)))

#perda de calor por unidade de comprimento 

def q(e):
    return (Ti-T_inf)/(R_cond(e)+R_conv(e))

#Potencia termica perdida 
def Q(e):
    return L*q

#Custo de energia acumulado no periodo 
def Ce(e):
    return pe*((L*q(e)*t)/1000)

#Custo instalado do isolamento 
def Ci(e):
    return ci*math.pi*L*((r1+e)**2-r1**2)

def C(e):
    return Ce(e)+Ci(e)

print("e=",e,"C(e)=",C(e),"Ce(e)=",Ce(e),"Ci(e)=",Ci(e))

with open("resultado7.txt", "w") as arquivo:
    arquivo.write("teste:\n")
    arquivo.write(f"\ne: {e}\n")
    arquivo.write(f"\nC(e): {C(e)}\n")
    arquivo.write(f"\nCi(e): {Ci(e)}\n")
    arquivo.write(f"\nCe(e): {Ce(e)}\n")
