"""
PPC1 — Runge-Kutta de quarta ordem para sedimentação de uma esfera.
MODELO SIMPLIFICADO: dv/dt = g*(rho_s-rho_f)/rho_s - c*v*abs(v),
                   dz/dt = v.
ATENÇÃO: o PDF discute modelos de arrasto; o coeficiente c depende do modelo físico
adotado na atividade. Confira a expressão de arrasto exigida pelo professor e ajuste c.
Aqui o foco é o algoritmo RK4, não substituir os parâmetros/modelo específicos do enunciado.
FUNÇÕES:
- derivadas(y): retorna as derivadas [dz/dt,dv/dt].
- rk4_passo(y,dt): combina quatro inclinações k1,k2,k3,k4 para avançar um passo.
- range(): repete a integração; list.append(): armazena os resultados.
"""
import math

rho_s,rho_f,g=2500.0,1000.0,9.81
c=0.5  # coeficiente de arrasto simplificado; substituir pelo modelo e parâmetros da atividade

def derivadas(y):
    z,v=y
    aceleracao=g*(rho_s-rho_f)/rho_s-c*v*abs(v)
    return (v,aceleracao)

def rk4_passo(y,dt):
    def soma(y,k,fator):
        return tuple(y[i]+fator*k[i] for i in range(len(y)))
    k1=derivadas(y)
    k2=derivadas(soma(y,k1,dt/2))
    k3=derivadas(soma(y,k2,dt/2))
    k4=derivadas(soma(y,k3,dt))
    return tuple(y[i]+dt*(k1[i]+2*k2[i]+2*k3[i]+k4[i])/6 for i in range(2))

if __name__=="__main__":
    dt=0.01; tempo=0.0; y=(0.0,0.0); dados=[]
    for _ in range(1000):
        dados.append((tempo,y[0],y[1]))
        y=rk4_passo(y,dt); tempo+=dt
    print("tempo(s), posição(m), velocidade(m/s)")
    for linha in dados[::100]: print(linha)
