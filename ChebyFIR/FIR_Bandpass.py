import numpy as np 
import matplotlib.pyplot as plt 
from scipy import signal 
import math
import cmath
import sympy
from sympy.abc import *
from sympy import *
import control
from numpy import cos,sin,pi
from mpmath import quad
import warnings
warnings.filterwarnings('ignore')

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

#Butterworth analog low pass filter parameters
filt_num=13
q=np.ceil(filt_num*0.1)-1
r=filt_num-10*q
bl=10+5*q+13*r
bh=bl+75
print(q,r,bl,bh)

samp_rate=600
tran_band=5
f_pass=[bl,bh]
f_stop_1=[0.00,bl-tran_band]
f_stop_2=[bh+tran_band,samp_rate/2]
delta_p=0.15
delta_s=0.15

def convert_to(f_sample,f):
    Omega_x=[]
    for i in range(len(f)):
        Omega_x.append(2*np.pi*f[i]/f_sample)
    return Omega_x 
Omega_pass=convert_to(samp_rate,f_pass)
Omega_stop_1=convert_to(samp_rate,f_stop_1)
Omega_stop_2=convert_to(samp_rate,f_stop_2)
print(Omega_pass,Omega_stop_1,Omega_stop_2)

A=find_A(delta_s)
wt=np.pi/60
N=find_order(A,wt)
beta=choose_beta(A,N)
print(A,N,beta,(A-8)/(2.285*2*wt))

M=int(N)+10
v=kaiser_window(M,0)
print(len(v))

wc_1=(Omega_pass[0]+Omega_stop_1[1])/2
wc_2=(Omega_pass[1]+Omega_stop_2[0])/2
def kaiser_tran(vec):
    m=[]
    t=len(vec)//2
    for i in range(-t,t+1):
        if i!=0:
            
            m.append(vec[t+i]*((np.sin(i*wc_2)-np.sin(i*wc_1))/(i*np.pi)))
        else:
            m.append(vec[t]*(wc_2-wc_1)/np.pi)
    return m    
        
p=kaiser_tran(v)
len(p)

complex_fun= lambda x:np.exp(1j*x)

ome=np.linspace(-np.pi,np.pi,20001)

mag=[]
ang=[]
t=len(p)//2
H_bp=0
for i in ome:
    
    for z in range(len(p)):
        H_bp=H_bp+complex_fun(-i*M)*p[z]*complex_fun(i*(t-z))
    mag.append(np.abs(complex(H_bp)))
    ang.append(np.rad2deg(np.angle(complex(H_bp))))
    H_bp=0
H_bp    

plt.figure(figsize=(20,20))
plt.plot(ome,mag,label="Magnitude Response",color="navy")

plt.xlabel(r'$\Omega_{BP}$', fontsize=13, labelpad=0, loc='center')
plt.ylabel(r'$|{H_{\mathrm{FIR,BP}}}(j\Omega_{BP})|$', fontsize=13, labelpad=37,loc='center', rotation=0)
plt.title(r'FIR Normalized Bandpass Magnitude response', fontsize=14, pad=13)
plt.axvline(x=Omega_pass[0], c='yellow', ls='--',label=r'$\Omega_{P1}$')
plt.axvline(x=Omega_pass[1], c='crimson', ls='--',label=r'$\Omega_{P2}$')
#plt.axvline(x=Om_cL, c='g', ls='--')
plt.axvline(x=Omega_stop_1[1], c='r', ls='--',label=r'$\Omega_{S1}$')
plt.axvline(x=Omega_stop_2[0], c='steelblue', ls='--',label=r'$\Omega_{S2}$')
plt.axhline(y=delta_s,color="green",ls='--',label="0.15")
plt.axhline(y=1-delta_p,color="black",ls='--',label="0.85")
plt.axhline(y=1+delta_p,color="brown",ls='--',label="1.15")
plt.axhline(y=1,color="lime",ls='--',label="1")
plt.legend()
plt.show()

plt.figure(figsize=(10,10))
#plt.plot(ome,np.unwrap(ang, period=360), label="Phase Response",color="black")
plt.plot(ome,ang, label="Phase Response",color="navy")
#plt.axvline(x=Omega_pass[0])
#plt.axvline(x=Omega_pass[1])
plt.xlabel("Frequency Response")
plt.ylabel("Phase")
plt.title("FIR Normalized Bandpass Filter Phase Response")
plt.legend()
plt.show()

plt.figure(figsize=(10,10))
plt.plot(ome,np.unwrap(ang, period=360), label="Phase Response",color="navy")
#plt.plot(ome,ang, label="Phase Response",color="red")
#plt.axvline(x=Omega_pass[0])
#plt.axvline(x=Omega_pass[1])
plt.xlabel("Frequency Response")
plt.ylabel("Phase")
plt.title("FIR Normalized Bandpass Filter Phase Response")
plt.legend()
plt.show()

ome_2=np.linspace(-300,300,20001)
plt.figure(figsize=(20,20))
plt.plot(ome_2,mag,label="Magnitude Response",color="lime")

plt.xlabel(r'$\Omega_{BP}$', fontsize=13, labelpad=0, loc='center')
plt.ylabel(r'$|{H_{\mathrm{FIR,BP}}}(j\Omega_{BP})|$', fontsize=13, labelpad=37,loc='center', rotation=0)
plt.title(r'FIR Un-normalized Bandpass Magnitude response', fontsize=14, pad=13)
plt.axvline(x=f_pass[0], c='yellow', ls='--',label=r'$\Omega_{P1}$')
plt.axvline(x=f_pass[1], c='crimson', ls='--',label=r'$\Omega_{P2}$')
#plt.axvline(x=Om_cL, c='g', ls='--')
plt.axvline(x=f_stop_1[1], c='r', ls='--',label=r'$\Omega_{S1}$')
plt.axvline(x=f_stop_2[0], c='steelblue', ls='--',label=r'$\Omega_{S2}$')
plt.axhline(y=delta_s,color="green",ls='--',label="0.15")
plt.axhline(y=1-delta_p,color="black",ls='--',label="0.85")
plt.axhline(y=1+delta_p,color="brown",ls='--',label="1.15")
plt.axhline(y=1,color="navy",ls='--',label="1")
plt.legend()
plt.show()

plt.figure(figsize=(10,10))
#plt.plot(ome_2,np.unwrap(ang, period=360), label="Phase Response",color="black")
plt.plot(ome_2,ang, label="Phase Response",color="navy")
#plt.axvline(x=Omega_pass[0])
#plt.axvline(x=Omega_pass[1])
plt.xlabel("Frequency Response")
plt.ylabel("Phase")
plt.title("FIR Un-normalized Bandpass Filter Phase Response")
plt.legend()
plt.show()

plt.figure(figsize=(10,10))
plt.plot(ome_2,np.unwrap(ang, period=360), label="Phase Response",color="navy")
#plt.plot(ome,ang, label="Phase Response",color="red")
#plt.axvline(x=Omega_pass[0])
#plt.axvline(x=Omega_pass[1])
plt.xlabel("Frequency Response")
plt.ylabel("Phase")
plt.title("FIR Un-normalized  Bandpass Filter Phase Response")
plt.legend()
plt.show()
