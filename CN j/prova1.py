import numpy as np


#Dados da questão 
k= 200 #condutividade termica 
h= 40 #Coeficiente convectivo 
Tb=100 #temperatura da base 
Tinf= 25 #Temperatura ambiente 
w=0.040 #Largura da aleta 
t=0.003 #altura da aleta 
Ac=w*t #Area da seção 
P = 2*(w+t) #Perimetro 
L=input() #comprimento 
L=float(L)
n=60

#dX=float(delta_X)
lam=30


#vetores 
def aletas(L):
    dX=L/n
    B=(h*P*(delta_X**2))/k*Ac
    daig= np.zeros(n)
    sub=np.zeros(n-1)
    sup=np.zeros(n-1)
    b=np.zeros(n)

    #preenchimento de nos 
    diag[0]=2.0+B
    sup[0]=-1
    b[0]=Tb+B*Tinf

    #nos internos de i=2 a n-1
    for i in range(1,n-1):
        sub[i-1]=-1.0
        diag[i]=2.0+B
        sup[i]=-1.0
        b[i]=B*Tinf

    # nos i=n
    sub[n-2]=-1.0
    diag[n-1]=1.0+(B/2.0)
    b[n-1] = (B/2)*Tinf

    #algoritimo de thomas
    cp=np.zeros(n)
    dp= np.zeros(n)
    T= np.zeros(n)

    cp[0]=sup[0]/diag[0]
    dp[0]=b[0]/diag[0]

    for i in range(1,n-1):
        den=diag[i]-sub[i-1]*cp[i-1]
        cp[i]=sup[i]/den
        dp[i]=(b[i]-sub[i-1]*dp[n-1])/den
    den=diag[n-1]-sub[n-2]*cp[n-2]
    dp[n-1]= (b[n-1]-sub[n-2]*dp[n-2])/den

    T[n-1]=dp[n-1]
    for i in range(n-2,-1,-1):
        T[i]=dp[i]-cp[i]*T[i+1]

    #taxa de calor 
    Q=k*Ac*(Tb-T[0])/dX
    return Q,T[0],T[-1]
def Q_fun(L):
    Q,_,_=aletas(L)
    return Q
def J_fun(L):
    return Q_fun(L)-(lam*L)


#Otimização

def secao(func_obj,a,b,tol=1e-5):
    phi=(1.0-np.sqrt(5.0))/2.0
    inv_phi=1/phi
    avaliacoes=0
    
    x1=b-inv_phi*(b-a)
    x2=a+ inv_phi*(b-a)
    f1=func_obj(x1)
    f2=func_obj(x2)
    avaliacoes += 2

    while (b-a)>tol:
        if f1 > f2:
            b=x2
            x2=x1
            f2=f1
            x1=b-inv_phi*(b-a)
            f1=func_obj(x1)
        else:
            a=x1
            x1=x2
            f1=f2
            x2=a+inv_phi*(b-a)
            f2= func_obj(x2)
        avaliacoes += 1

    L_opt= (a+b)/2
    return L_opt,avaliacoes




#busca de raiz 
def bissec(func,a,b,tol=1e-5):
    fa=func(a)
    fb=func(b)
    if fa * fb > 0:
        raise ValueError("a funcão deve ter sinal trocado")
    iter=0
    while(b-a)/2.0>tol:
        c=(a+b)/2.0
        fc=func(c)
        iter +=1
        if fc== 0:
            break
    elif fa * f c< 0:
        b=c
        fb=fc
    else:
        a=c
    fa=fc
    return(a+b)/2.0,iter





#Pois o maximo desenpenho da aleta, levando em conta o material usado e a taxa de remoção de calor, não necessariamene ira sempre crescer quando aumentamos a aleta pois ao mesmo temo que ela ira aumentar o tanto de material necessario ela não ira aumentar proporcionalmente a troca de calor 
