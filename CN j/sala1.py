x_1 = 0
x_2 = 1.5
x_v = 0.7023
E_a=2
def F(x):
    altura=((0.471405*(20*x)**(5/3))/((20+(2*x))**(2/3)))-5
    return altura

#F(x)=(0.471405*(20*x)**((5/3)))/((20+(2*x))**(2/3))

if F(x_1)*F(x_2)<0:
    
    x_m=(x_1+x_2)/2
    print(F(x_1),F(x_2),F(x_m))
     while E_a >= 0.05:
         x_m=(x_1+x_2)/2
         if F(x_1)*F(x_m)<0:
             x_2=x_m
         else:
             x_1=x_m
    E_a =(abs(x_m-x_v)/x_v)*100
    print(x_1,x_2)

else:
    print("erro")
    print(F(x_1))
    print(F(x_2))
