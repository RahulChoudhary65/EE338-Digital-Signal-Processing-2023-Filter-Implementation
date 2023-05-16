import numpy as np 
import matplotlib.pyplot as plt 
from scipy import signal 
import math
import cmath
import sympy
from sympy.abc import *
from sympy import *
import control
import scipy as sp
import scipy
import scipy.integrate as integrate
import scipy.special

from numpy import sqrt, sin, cos, pi
import warnings
warnings.filterwarnings('ignore')


from scipy.special import ellipk as K
from scipy.special import ellipkinc as K1
from scipy.special import ellipe as E
from scipy.special import ellipeinc as E1
from scipy.special import ellipj as scdn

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
        Omega_x.append(np.tan(np.pi*f[i]/f_sample))
    return Omega_x 


Omega_pass=convert_to(samp_rate,f_pass)
Omega_stop_1=convert_to(samp_rate,f_stop_1)
Omega_stop_2=convert_to(samp_rate,f_stop_2)
print(Omega_pass,Omega_stop_1,Omega_stop_2)

Omega_0=np.sqrt(Omega_pass[0]*Omega_pass[1])
B=np.abs(Omega_pass[0]-Omega_pass[1])
print(Omega_0,B)

Omega_p=1
Omega_L=[]

Omega_L.append(float('-inf'))
Omega_L.append((Omega_stop_1[1]**2-Omega_0**2)/(B*Omega_stop_1[1]))
Omega_L.append((Omega_pass[0]**2-Omega_0**2)/(B*Omega_pass[0]))
Omega_L.append((Omega_0**2-Omega_0**2)/(B*Omega_0))
Omega_L.append((Omega_pass[1]**2-Omega_0**2)/(B*Omega_pass[1]))
Omega_L.append((Omega_stop_2[0]**2-Omega_0**2)/(B*Omega_stop_2[0]))
Omega_L.append(float('inf'))
#print(Omega_L)
Omega_LS=min(np.abs(Omega_L[1]),Omega_L[5])
Omega_LP=np.ceil(np.abs(Omega_L[2]))
print(Omega_LS,Omega_LP)

#let's define some new parameters
Gp=1-delta_p
Gs=delta_s
Ap=-20*np.log10(Gp)
As=-20*np.log10(Gs)
epsip=np.sqrt(1/Gp**2-1)
epsis=np.sqrt(1/Gs**2-1)
k=Omega_LP/Omega_LS #selectivity parameter
k1=epsip/epsis # discrimination parameters
print(Ap,As,epsip,epsis,Gp,Gs,k,k1,1/k1)

#minimum order is
N_min=int(np.ceil((K(k**2)*K(1-k1**2))/(K(1-k**2)*K(k1**2))))
L=int(np.floor(N_min/2))
r=int(N_min%2)
H0=Gp**(1-r)
print(N_min,L,r,H0,(K(k**2)*K(1-k1**2))/(K(1-k**2)*K(k1**2)))

u1=K(k**2)/4
u2=K(k**2)*3/4
u=[u1,u2]
p=[]
for i in u:
    t=np.array(scdn(i,k**2))
    p.append(t[1]/t[2])
print(p)

total_zero=[]
for i in range(L):
    total_zero.append(1j/(k*p[i]))
    total_zero.append(-1j/(k*p[i]))
total_zero  

pole_par=np.array([-0.0530+0.9946*1j ,-0.3468+0.5953*1j])
pole_full=[]
for i in range(L):
    pole_full.append(pole_par[i])
    pole_full.append(np.conj(pole_par[i]))
pole_full 
H_lp=1
for i in total_zero:
    H_lp=H_lp*(s-i)/i
for j in pole_full:
    H_lp=H_lp*j/(s-j)
np.abs(complex(H_lp.subs(s,1j))) 
H_lp*=H0
print(H_lp.expand())

ome=np.linspace(-2,2,2000)
mag=[]
ang=[]
for i in ome:
    temp=H_lp.subs(s,1j*i).expand()
    mag.append(np.abs(complex(temp)))
    ang.append(np.rad2deg(np.angle(complex(temp))))

plt.figure(figsize=(20,20))
plt.plot(ome,mag,label="Elliptic Lowpass Magnitude Response",color="navy")

plt.xlabel(r'$\Omega_L$', fontsize=13, labelpad=0, loc='center')
plt.ylabel(r'$|{H_{\mathrm{analog,LPF}}}(j\Omega_L)|$', fontsize=13, labelpad=37, rotation=0)
plt.title(r'Magnitude response', fontsize=14, pad=13)
plt.axvline(x=Omega_LP, c='b', ls='--',label=r'$\Omega_P$')
#plt.axvline(x=Om_cL, c='g', ls='--')
plt.axvline(x=Omega_LS, c='r', ls='--',label=r'$\Omega_S$')
plt.axhline(y=delta_s,color="green",ls='--',label="0.15")
plt.axhline(y=1-delta_p,color="black",ls='--',label="0.85")
plt.axhline(y=1,color="brown",ls='--',label="1")
plt.legend()
plt.show()

plt.figure(figsize=(10,10))
plt.plot(ome,ang,label="Elliptic Lowpass Phase Response",color="indigo")
plt.xlabel("Linear Frequency Axis")
plt.ylabel("Phase")
plt.title("Phase Response")
plt.legend()
plt.show()

H_bp=1
for i in total_zero:
    H_bp=H_bp*((s**2+Omega_0**2)/(B*s)-i)/i
for j in pole_full:
    H_bp=H_bp*j/((s**2+Omega_0**2)/(B*s)-j)
H_bp*=H0
H_bp.expand()

band_mag=[]
band_ang=[]
for i in ome:
    temp=H_bp.subs(s,1j*i).expand()
    band_mag.append(np.abs(complex(temp)))
    band_ang.append(np.rad2deg(np.angle(complex(temp))))

plt.figure(figsize=(20,20))
plt.plot(ome,band_mag,label="Elliptic Analog Bandpass Magnitude Response",color="navy")

plt.xlabel(r'$\Omega_{BP}$', fontsize=13, labelpad=0, loc='center')
plt.ylabel(r'$|{H_{\mathrm{analog,BPF}}}(j\Omega_{BP})|$', fontsize=13, labelpad=37, rotation=0)
plt.title(r'Magnitude response', fontsize=14, pad=13)
plt.axvline(x=Omega_pass[0], c="blue", ls='--',label=r'$\Omega_{P1}$')
plt.axvline(x=Omega_stop_1[1], c="pink", ls='--',label=r'$\Omega_{S1}$')
plt.axvline(x=Omega_stop_2[0], c="brown", ls='--',label=r'$\Omega_{S2}$')
#plt.axvline(x=Om_cL, c='g', ls='--')
plt.axvline(x=Omega_pass[1], c='r', ls='--',label=r'$\Omega_{P2}$')
plt.axhline(y=delta_s,color="green",ls='--',label="0.15")
plt.axhline(y=1-delta_p,color="black",ls='--',label="0.85")
plt.axhline(y=1,color="lime",ls='--',label="1")
plt.legend()
plt.show()

plt.figure(figsize=(10,10))
plt.plot(ome,band_ang,label="Elliptic Analog Bandpass  Phase Response",color="indigo")
plt.xlabel("Frequency Response")
plt.ylabel("Phase")
plt.title("Phase Response")
plt.legend()
plt.show()

H_bp_dig=1
for i in total_zero:
    H_bp_dig=H_bp_dig*((s-1)**2+(Omega_0*(s+1))**2-i*B*(s**2-1))/(i*B*(s**2-1))
for j in pole_full:
    H_bp_dig=H_bp_dig*(j*B*(s**2-1))/((s-1)**2+(Omega_0*(s+1))**2-j*B*(s**2-1))
H_bp_dig*=H0
print(H_bp_dig.expand())

omega_dig=np.linspace(0,2*np.pi,3000)
band_mag_dig=[]
band_ang_dig=[]
for i in omega_dig:
    temp=H_bp_dig.subs(s,np.cos(i)+1j*np.sin(i)).expand()
    band_mag_dig.append(np.abs(complex(temp)))
    band_ang_dig.append(np.rad2deg(np.angle(complex(temp))))
#for Ohm in range(1, 6):
 #   temp = H_lp.subs(s, 1j*Ohm).expand()
  #  print(np.angle(complex(temp)))

plt.figure(figsize=(8,8))
plt.plot(omega_dig,band_mag_dig,label="Elliptic Normalized Digital Bandpass Magnitude Response",color="navy")

plt.xlabel(r'$\Omega_{BP}$', fontsize=13, labelpad=0, loc='center')
plt.ylabel(r'$|{H_{\mathrm{Digital,BPF}}}(j\Omega_{BP})$', fontsize=13, labelpad=37, rotation=0)
plt.title(r'Magnitude response', fontsize=14, pad=13)
plt.axvline(x=2*np.pi*f_pass[0]/samp_rate, c='b', ls='--',label=r'$\Omega_{P1}$')
#plt.axvline(x=Om_cL, c='g', ls='--')
plt.axvline(x=2*np.pi*f_pass[1]/samp_rate, c='r', ls='--',label=r'$\Omega_{P2}$')
plt.axvline(x=2*np.pi*f_stop_1[1]/samp_rate, c="brown", ls='--',label=r'$\Omega_{S1}$')
plt.axvline(x=2*np.pi*f_stop_2[0]/samp_rate, c="black", ls='--',label=r'$\Omega_{S2}$')
plt.axhline(y=delta_s,color="green",ls='--',label="0.15")
plt.axhline(y=1-delta_p,color="black",ls='--',label="0.85")
plt.legend()
plt.show() 

plt.figure(figsize=(10,10))
plt.plot(omega_dig,band_ang_dig,label="Elliptic Normalized Digital Bandpass Phase Response",color="indigo")
plt.xlabel("Normalized Frequency Axis")
plt.ylabel("Phase")
plt.title("Phase Response")
plt.legend()
plt.show()   

omega_dig1=np.linspace(0,600,3000)
    



plt.figure(figsize=(8,8))
plt.plot(omega_dig1,band_mag_dig,label="Elliptic Un-normalized  Digital Bandpass Magnitude Response",color="navy")

plt.xlabel(r'$\Omega_{BP}$', fontsize=13, labelpad=0, loc='center')
plt.ylabel(r'$|{H_{\mathrm{Digital,BPF}}}(j\Omega_{BP})$', fontsize=13, labelpad=37, rotation=0)
plt.title(r'Magnitude response', fontsize=14, pad=13)
plt.axvline(x=f_pass[0], c='b', ls='--',label=r'$\Omega_{P1}$')
#plt.axvline(x=Om_cL, c='g', ls='--')
plt.axvline(x=f_pass[1], c='r', ls='--',label=r'$\Omega_{P2}$')
plt.axvline(x=f_stop_1[1], c="brown", ls='--',label=r'$\Omega_{S1}$')
plt.axvline(x=f_stop_2[0], c="black", ls='--',label=r'$\Omega_{S2}$')
plt.axhline(y=delta_s,color="green",ls='--',label="0.15")
plt.axhline(y=1-delta_p,color="black",ls='--',label="0.85")
plt.legend()
plt.show() 

plt.figure(figsize=(10,10))
plt.plot(omega_dig1,band_ang_dig,label="Elliptic Un-normalized Digital Bandpass Phase Response",color="indigo")
plt.xlabel("Un-normalized Frequency Axis")
plt.ylabel("Phase")
plt.title("Phase Response")
plt.legend()
plt.show()  