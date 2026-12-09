b=4
z=1.5
g=9.81
Q=float(input("valor de Q"))

20
H0=0.5
H1=1
H2=1.5
tol=1
k=0




def F(H):
    return (g*z**3*H**6)+(3*g*b*z**2*H**5)+(3*g*b**2*z*H**4)+(g*b**3*H**3)-(2*Q**2*z*H)-(Q**2*b)
#def F(H):
    return (g*z**3*H**6)+(3*g*b*z**2*H**5)+(3*g*b**2*z*H**4)+(g*b**3*H**3)-(2*Q**2*z*H)-(Q**2*b)
#def F(H):
    return (g*z**3*H**6)+(3*g*b*z**2*H**5)+(3*g*b**2*z*H**4)+(g*b**3*H**3)-(2*Q**2*z*H)-(Q**2*b)

print("F(H0)=",F(H0))
print("F(H1)=",F(H1))
print("F(H2)=",F(H2))

while tol>1e-8:

    h0=H1-H0
    h1= H2-H1

    del_0= (F(H1)-F(H0))/h0
    del_1= (F(H2)-F(H1))/h1

    a=(del_1-del_0)/(h1+h0)
    b_m= a*h1+del_1
    c=F(H2)

    print("b_m=", b_m)

    D= (b_m**2-4*a*c)**(1/2)
    #if D<0:
        #exit

    print ("discriminante=", D)

    if abs(b_m+D)>abs(b_m-D):
        E=b_m+D
        print("E=b_m+D=",E)
    else:
        E=b_m-D
        print("E=b_m-D=",E)

    delH= -(2*c)/E

    H3=H2+delH

    tol=abs(H3-H2)
    H0=H1
    H1=H2
    H2=H3

    
    k=k+1


print("k=",k)
print("H0=", H0)
print("H1=", H1)
print("H2=", H2)
print("H3=",H3)

