"""
PPC2 — Método de Bairstow para raízes de um polinômio.
REPRESENTAÇÃO: coeficientes em ordem decrescente, por exemplo x³-6x²+11x-6 -> [1,-6,11,-6].
IDEIA: dividir repetidamente por x²-r*x-s; ajustar r,s usando resíduos e derivadas da divisão.
FUNÇÕES:
- bairstow(coef): itera r,s, extrai raízes do fator quadrático e reduz o polinômio.
- divisao_sintetica(coef,r,s): calcula coeficientes auxiliares b e c.
- cmath.sqrt(): calcula raízes, inclusive complexas, do fator quadrático.
LIMITAÇÃO: implementação didática; use estimativas iniciais adequadas e confira os resíduos.
"""
import cmath

def divisao_sintetica(a,r,s):
    n=len(a)-1
    b=[0.0]*(n+1); c=[0.0]*(n+1)
    b[0]=a[0]
    b[1]=a[1]+r*b[0]
    for i in range(2,n+1):
        b[i]=a[i]+r*b[i-1]+s*b[i-2]
    c[0]=b[0]
    c[1]=b[1]+r*c[0]
    for i in range(2,n):
        c[i]=b[i]+r*c[i-1]+s*c[i-2]
    return b,c

def bairstow(coef,r=0.1,s=-0.1,tol=1e-10,max_iter=1000):
    a=[float(v) for v in coef]
    raizes=[]
    while len(a)>3:
        convergiu=False
        for _ in range(max_iter):
            b,c=divisao_sintetica(a,r,s)
            n=len(a)-1
            det=c[n-2]**2-c[n-3]*c[n-1]
            if abs(det)<1e-14:
                r+=0.01; s-=0.01
                continue
            dr=(-b[n-1]*c[n-2]+b[n]*c[n-3])/det
            ds=(-b[n]*c[n-2]+b[n-1]*c[n-1])/det
            r+=dr; s+=ds
            if max(abs(dr),abs(ds))<tol:
                convergiu=True; break
        if not convergiu:
            raise RuntimeError("Bairstow não convergiu; tente outros r,s iniciais.")
        # x²-r*x-s=0
        disc=cmath.sqrt(r*r+4*s)
        raizes.extend([(r+disc)/2,(r-disc)/2])
        b,_=divisao_sintetica(a,r,s)
        a=b[:-2]  # quociente após divisão pelo fator quadrático
    if len(a)==3:
        disc=cmath.sqrt(a[1]**2-4*a[0]*a[2])
        raizes.extend([(-a[1]+disc)/(2*a[0]),(-a[1]-disc)/(2*a[0])])
    elif len(a)==2:
        raizes.append(-a[1]/a[0])
    return raizes

if __name__=="__main__":
    # Exemplo de teste: (x-1)(x-2)...(x-7)
    coef=[1,-28,322,-1960,6769,-13132,13068,-5040]
    roots=bairstow(coef,r=1.0,s=-2.0)
    print("Raízes calculadas:")
    for r in roots: print(r)
