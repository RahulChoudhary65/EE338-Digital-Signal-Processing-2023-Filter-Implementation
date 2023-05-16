import numpy as np 
import matplotlib.pyplot as plt 
from scipy import signal 
import math
import cmath
import sympy
from sympy.abc import *
from sympy import *
import control

import warnings
warnings.filterwarnings('ignore')

#Butterworth analog low pass filter parameters
filt_num=13
q=np.ceil(filt_num*0.1)-1
r=filt_num-10*q
bl=20+3*q+11*r
bh=bl+40
print(q,r,bl,bh)

samp_rate=425
tran_band=5
f_stop=[bl,bh]
f_pass_1=[0.00,bl-tran_band]
f_pass_2=[bh+tran_band,samp_rate/2]
delta_p=0.15
delta_s=0.15


def convert_to(f_sample,f):
    Omega_x=[]
    for i in range(len(f)):
        Omega_x.append(np.tan(np.pi*f[i]/f_sample))
    return Omega_x    
Omega_stop=convert_to(samp_rate,f_stop)
Omega_pass_1=convert_to(samp_rate,f_pass_1)
Omega_pass_2=convert_to(samp_rate,f_pass_2)
print(Omega_stop,Omega_pass_1,Omega_pass_2)

Omega_0=np.sqrt(Omega_pass_1[1]*Omega_pass_2[0])
B=np.abs(Omega_pass_1[1]-Omega_pass_2[0])
print(Omega_0,B)

Omega_L=[]
Omega_L.append((B*Omega_stop[0])/(-Omega_stop[0]**2+Omega_0**2))
Omega_L.append((B*Omega_stop[1])/(-Omega_stop[1]**2+Omega_0**2))
Omega_L.append((B*Omega_pass_1[1])/(-Omega_pass_1[1]**2+Omega_0**2))
#print(Omega_L)
Omega_LS=min(np.abs(Omega_L[0]),np.abs(Omega_L[1]))
Omega_LP=np.ceil(np.abs(Omega_L[2]))
print(Omega_LS,Omega_LP)

D_1=1/((1-delta_p)**2)-1
D_2=1/(delta_s**2)-1
p1=np.sqrt(D_2/D_1)
p2=Omega_LS/Omega_LP
N_min=np.ceil(np.arccosh(p1)/np.arccosh(p2))
M=np.arccosh(p1)/np.arccosh(p2)
epsilon=np.sqrt(D_1)
print(D_1,D_2,M,N_min,epsilon)#Omega_LS/(D_2**(1/(2*N_min))))

#s = symbols('s')
root_coeff=1 - 0.3840830449826991*(16*s**5 + 20*s**3 + 5*s)**2
root_coeff.expand()

coeff=[-98.325259515571,0,-245.813148788927,0,-215.086505190311,0,-76.8166089965398,0,-9.60207612456748,0,1]
root_1=np.roots(coeff) 

omega_root=[]
n=len(root_1)
for i in range(n):
    if root_1[i].real<0:
        omega_root.append(root_1[i])


H_bs_dig=1
for i in range(len(omega_root)):
    H_bs_dig*=omega_root[i]*((s-1)**2+((s+1)**2)*Omega_0**2)/(B*(s**2-1)-omega_root[i]*((s-1)**2+((s+1)**2)*Omega_0**2))
print(H_bs_dig.expand())  


omega_dig=np.linspace(0,2*np.pi,3000)
band_mag_dig=[]
band_ang_dig=[]
for i in omega_dig:
    temp=H_bs_dig.subs(s,np.cos(i)+1j*np.sin(i)).expand()
    band_mag_dig.append(np.abs(complex(temp)))
    band_ang_dig.append(np.rad2deg(np.angle(complex(temp))))


def modif_bessel_orzero_firstkind(t):
    f=1
    tolerance=1.0e-24
    l=1
    while true:
        val=((t/2)**(l)/np.math.factorial(l))**2
        f+=val
        l+=1
        if(val<tolerance):
            break
    return f        
        
    

def kaiser_window(N,beta):
    v=[]
    for i in range(-N,N+1):
        v.append(modif_bessel_orzero_firstkind(beta*N*np.sqrt(1-(i/N)**2))/modif_bessel_orzero_firstkind(beta*N))
    return v   

def choose_alpha(A):
    if A>50:
        return 0.1102*(A-8.7)
    elif 21<=A<=50:
        return 0.5842*(A-21)**(0.4)+0.07886*(A-21)
    else:
        return 0

def choose_beta(A,N):
    return choose_alpha(A)/N

def find_A(delta):
    return -20*np.log10(delta)

def find_order(A,wt):
    return np.ceil((A-8)/(2.285*2*wt))



def convert_to1(f_sample,f):
    Omega_x=[]
    for i in range(len(f)):
        Omega_x.append(2*np.pi*f[i]/f_sample)
    return Omega_x 
Omega_pass_11=convert_to1(samp_rate,f_pass_1)
Omega_stop1=convert_to1(samp_rate,f_stop)
Omega_pass_21=convert_to1(samp_rate,f_pass_2)
print(Omega_pass_11,Omega_stop1,Omega_pass_21)

A=find_A(delta_s)
wt=2*5*np.pi/425
N=find_order(A,wt)
beta=choose_beta(A,N)
print(A,N,beta,(A-8)/(2.285*2*wt))

M=int(N)+7
v=kaiser_window(M,0)
print(len(v))

wc_1=(Omega_pass_11[1]+Omega_stop1[0])/2
wc_2=(Omega_pass_21[0]+Omega_stop1[1])/2
def kaiser_tran(vec):
    m=[]
    t=len(vec)//2
    for i in range(-t,t+1):
        if i!=0:
            
            m.append(vec[t+i]*((-np.sin(i*wc_2)+np.sin(i*wc_1))/(i*np.pi)))
        else:
            m.append(vec[t]*(1-(wc_2-wc_1)/np.pi))
    return m    
        
p=kaiser_tran(v)
len(p)

complex_fun= lambda x:np.exp(1j*x)


mag=[]
ang=[]
t=len(p)//2
H_bs=0
for i in omega_dig:
    
    for z in range(len(p)):
        H_bs=H_bs+complex_fun(-i*M)*p[z]*complex_fun(i*(t-z))
    mag.append(np.abs(complex(H_bs)))
    ang.append(np.rad2deg(np.angle(complex(H_bs))))
    H_bs=0
H_bs    


plt.plot(omega_dig,mag,label="FIR Bandstop Magnitude Response",color="navy")
plt.plot(omega_dig,band_mag_dig,label="Chebyshev Bandstop Magnitude Response",color="lime")

plt.xlabel(r'$\Omega_{BS}$', fontsize=13, labelpad=0, loc='center')
plt.ylabel("Comparison between Magnitude Responses")
plt.title(r'Comparison between FIR and Chebyshev Normalized Bandstop Magnitude response for same specification', fontsize=14, pad=13)
plt.axvline(x=Omega_pass_11[1], c='yellow', ls='--',label=r'$\Omega_{P1}$')
plt.axvline(x=Omega_pass_21[0], c='crimson', ls='--',label=r'$\Omega_{P2}$')
#plt.axvline(x=Om_cL, c='g', ls='--')
plt.axvline(x=Omega_stop1[0], c='r', ls='--',label=r'$\Omega_{S1}$')
plt.axvline(x=Omega_stop1[1], c='steelblue', ls='--',label=r'$\Omega_{S2}$')
plt.axhline(y=delta_s,color="green",ls='--',label="0.15")
plt.axhline(y=1-delta_p,color="black",ls='--',label="0.85")
plt.axhline(y=1+delta_p,color="brown",ls='--',label="1.15")
plt.axhline(y=1,color="orange",ls='--',label="1")
plt.legend()
plt.show()


plt.plot(omega_dig,band_ang_dig, label="Chebyshev Normalized Phase Response",color="red")
plt.plot(omega_dig,ang, label="FIR Normalized Phase Response",color="navy")
#plt.axvline(x=Omega_pass[0])
#plt.axvline(x=Omega_pass[1])
plt.xlabel("Frequency Response")
plt.ylabel("Phase Response")
plt.title("Comparison between FIR and Chebyshev  Filter Normalized Bandstop Phase Responses for same specifications")
plt.legend()
plt.show()



ome_2=np.linspace(0,425,3000)

plt.plot(ome_2,mag,label="FIR Bandstop Magnitude Response",color="navy")
plt.plot(ome_2,band_mag_dig,label="Chebyshev Bandstop Magnitude Response",color="lime")

plt.xlabel(r'$\Omega_{BS}$', fontsize=13, labelpad=0, loc='center')
plt.ylabel("Comparison between Magnitude Responses")
plt.title(r'Comparison between FIR and Chebyshev Un-normalized Bandstop Magnitude response for same specification', fontsize=14, pad=13)
plt.axvline(x=f_pass_1[1], c='yellow', ls='--',label=r'$\Omega_{P1}$')
plt.axvline(x=f_pass_2[0], c='crimson', ls='--',label=r'$\Omega_{P2}$')
#plt.axvline(x=Om_cL, c='g', ls='--')
plt.axvline(x=f_stop[0], c='r', ls='--',label=r'$\Omega_{S1}$')
plt.axvline(x=f_stop[1], c='steelblue', ls='--',label=r'$\Omega_{S2}$')
plt.axhline(y=delta_s,color="green",ls='--',label="0.15")
plt.axhline(y=1-delta_p,color="black",ls='--',label="0.85")
plt.axhline(y=1+delta_p,color="brown",ls='--',label="1.15")
plt.axhline(y=1,color="orange",ls='--',label="1")
plt.legend()
plt.show()


plt.plot(ome_2,band_ang_dig, label="Chebyshev Un-normalized Phase Response",color="lime")
plt.plot(ome_2,ang, label="FIR Un-normalized Phase Response",color="navy")
#plt.axvline(x=Omega_pass[0])
#plt.axvline(x=Omega_pass[1])
plt.xlabel("Frequency Response")
plt.ylabel("Phase Response")
plt.title("Comparison between FIR and Chebyshev  Filter Un-normalized Bandstop Phase Responses for same specifications")
plt.legend()
plt.show()
