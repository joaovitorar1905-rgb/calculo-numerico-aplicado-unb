import math

#dados 
Q=0.05
g= 9.81
max_int= 100
tol = 1e-8


L1= 30
D1= 0.1
f1= 0.02
K1= 1.5
Q1= 0.03

L2= 20
D2= 0.08
f2= 0.022
K2= 1
Kv=8
Q2= 0.02 


R1= (f1*L1/D1+K1)*8/(g*math.pi**2*D1**4)
R2= (f2*L2/D2+K2+Kv)*8/(g*math.pi**2*D2**4)
print ("R1=",R1 ,"R2=", R2 )


def F1(Q1,Q2):
    return Q1 + Q2 - Q

def F2(Q1,Q2):
    return R1*Q1**2 - R2*Q2**2

print("F1=",F1(Q1,Q2), "F2=",F2(Q1,Q2))
def jacobiana(Q1,Q2):
    a=1
    b=1
    c= 2*R1*Q1
    d= 2*R2*Q2
for k in range(max_int):
    f1=F1(Q1,Q2)
    f2= F2(Q1,Q2)

    a,b,c,d = jacobiana(Q1,Q2)
    
    D = a*d- b*c
    dQ1= (-F1*d + b*F2)/D
    dQ2  = (-a*F2 + F1*c)/D

    Q1 += dQ1
    Q2 += dQ2

    print (k=1,)

    if max(abs(dQ1), abs(dQ2))< tol:
        break

print ("Q1=",Q1, "Q2=",Q2)
