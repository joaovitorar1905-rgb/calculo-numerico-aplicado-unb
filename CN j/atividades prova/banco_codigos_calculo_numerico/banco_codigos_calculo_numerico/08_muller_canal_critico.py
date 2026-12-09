"""
ATIVIDADE: método de Müller para profundidade crítica de canal trapezoidal.
PROBLEMA: achar H>0 tal que Q²*T/(g*A³)=1, com A=H*(b+zH), T=b+2zH.
FUNÇÕES:
- f(H,Q): resíduo da condição crítica.
- muller(x0,x1,x2): ajusta parábola por três pontos e calcula a próxima aproximação.
- cmath.sqrt(): permite raiz quadrada real ou complexa; escolhe denominador de maior módulo.
- csv.writer(): grava Q e Hc em arquivo CSV.
- matplotlib.pyplot: produz gráfico Hc versus Q (instale matplotlib se necessário).
"""
import cmath, csv
import matplotlib.pyplot as plt

b,z,g=4.0,1.5,9.81

def f(H,Q):
    A=H*(b+z*H)
    T=b+2*z*H
    return Q**2*T/(g*A**3)-1

def muller(x0,x1,x2,Q,tol=1e-10,max_iter=100):
    for _ in range(max_iter):
        f0,f1,f2=f(x0,Q),f(x1,Q),f(x2,Q)
        h0,h1=x1-x0,x2-x1
        if abs(h0)<1e-15 or abs(h1)<1e-15: raise ValueError("Pontos iniciais repetidos.")
        d0=(f1-f0)/h0; d1=(f2-f1)/h1
        a=(d1-d0)/(h1+h0)
        bb=a*h1+d1
        c=f2
        disc=cmath.sqrt(bb*bb-4*a*c)
        den1,den2=bb+disc,bb-disc
        den=den1 if abs(den1)>abs(den2) else den2
        if abs(den)<1e-15: raise ZeroDivisionError("Denominador de Müller próximo de zero.")
        dx=-2*c/den
        x3=x2+dx
        if abs(dx)<tol: return x3.real if abs(x3.imag)<1e-8 else x3
        x0,x1,x2=x1,x2,x3
    raise RuntimeError("Müller não convergiu.")

if __name__=="__main__":
    vazoes=[5,10,15,20,25,30,35,40]
    resultados=[]
    for Q in vazoes:
        raiz=muller(0.2,0.8,1.5,Q)
        if isinstance(raiz,complex) or raiz<=0:
            raise ValueError(f"Raiz não física para Q={Q}: {raiz}")
        resultados.append((Q,raiz))
        print(f"Q={Q:>2} m³/s -> Hc={raiz:.8f} m; resíduo={f(raiz,Q):.3e}")
    with open("profundidade_critica.csv","w",newline="",encoding="utf-8") as arq:
        w=csv.writer(arq); w.writerow(["Q_m3_s","Hc_m"]); w.writerows(resultados)
    plt.plot([r[0] for r in resultados],[r[1] for r in resultados],"o-")
    plt.xlabel("Vazão Q (m³/s)"); plt.ylabel("Profundidade crítica Hc (m)")
    plt.grid(True); plt.tight_layout(); plt.show()
