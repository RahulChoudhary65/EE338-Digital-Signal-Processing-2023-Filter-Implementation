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

H_lp=1
for i in range(len(omega_root)):
    H_lp*=omega_root[i]/(s-omega_root[i])
print(H_lp.expand())  

ome=np.linspace(-2,2,4000)
mag=[]
ang=[]
for i in ome:
    temp=H_lp.subs(s,1j*i).expand()
    mag.append(np.abs(complex(temp)))
    ang.append(np.rad2deg(np.angle(complex(temp))))

plt.figure(figsize=(15,15))
plt.plot(ome,mag,label="Analog Lowpass Magnitude Response",color="navy")

plt.xlabel(r'$\Omega_L$', fontsize=13, labelpad=0, loc='center')
plt.ylabel(r'$|{H_{\mathrm{analog,LPF}}}(j\Omega_L)|$', fontsize=13, labelpad=0, rotation=0)
plt.title(r'Magnitude response', fontsize=14, pad=13)
plt.axvline(x=Omega_LP, c='b', ls='--',label=r'$\Omega_P$')
#plt.axvline(x=Om_cL, c='g', ls='--')
plt.axvline(x=Omega_LS, c='r', ls='--',label=r'$\Omega_S$')
plt.axhline(y=delta_s,color="green",ls='--',label="0.15")
plt.axhline(y=1-delta_p,color="black",ls='--',label="0.85")
plt.legend()
plt.show()

plt.figure(figsize=(15,15))
plt.plot(ome,ang,label="Analog Lowpass Phase Response",color="navy")
plt.xlabel("Frequency Response")
plt.ylabel("Phase")
plt.title("Phase Response")
plt.legend()
plt.show()


H_bs=1
for i in range(len(omega_root)):
    H_bs*=omega_root[i]*(s*s+Omega_0*Omega_0)/(B*s-(s*s+Omega_0*Omega_0)*omega_root[i])
print(H_bs.expand())  

band_ome=np.linspace(-1.1,1.1,2200)
band_mag=[]
band_ang=[]
for i in band_ome:
    temp=H_bs.subs(s,1j*i).expand()
    band_mag.append(np.abs(complex(temp)))
    band_ang.append(np.rad2deg(np.angle(complex(temp))))
#for Ohm in range(1, 6):
 #   temp = H_lp.subs(s, 1j*Ohm).expand()
  #  print(np.angle(complex(temp)))

plt.figure(figsize=(15,15))
plt.plot(band_ome,band_mag,label="Analog Band-stop Magnitude Response",color="navy")

plt.xlabel(r'$\Omega_L$', fontsize=13, labelpad=0, loc='center')
plt.ylabel(r'$\left|{H_{\mathrm{analog,BSF}}}(j\Omega_L)\right|$', fontsize=13, labelpad=0, rotation=0)
plt.title(r'Magnitude response', fontsize=14, pad=13)
plt.axvline(x=Omega_stop[0], c='b', ls='--',label=r'$\Omega_S1$')
#plt.axvline(x=Om_cL, c='g', ls='--')
plt.axvline(x=Omega_stop[1], c='r', ls='--',label=r'$\Omega_S2$')
plt.axvline(x=Omega_pass_1[1], c="turquoise", ls='--',label=r'$\Omega_P1$')
plt.axvline(x=Omega_pass_2[0], c="skyblue", ls='--',label=r'$\Omega_P2$')
plt.axhline(y=delta_s,color="green",ls='--',label="0.15")
plt.axhline(y=1-delta_p,color="black",ls='--',label="0.85")
plt.legend()
plt.show()


plt.figure(figsize=(15,15))
plt.plot(band_ome,band_ang,label="Analog Bandstop Phase Response",color="indigo")
plt.xlabel("Frequency Response")
plt.ylabel("Phase")
plt.title("Phase Response")
plt.legend()
plt.show()


H_bs_dig=1
for i in range(len(omega_root)):
    H_bs_dig*=omega_root[i]*((s-1)**2+((s+1)**2)*Omega_0**2)/(B*(s**2-1)-omega_root[i]*((s-1)**2+((s+1)**2)*Omega_0**2))
print(H_bs_dig.expand())  


omega_dig=np.linspace(0,np.pi,4000)
band_mag_dig=[]
band_ang_dig=[]
for i in omega_dig:
    temp=H_bs_dig.subs(s,np.cos(i)+1j*np.sin(i)).expand()
    band_mag_dig.append(np.abs(complex(temp)))
    band_ang_dig.append(np.rad2deg(np.angle(complex(temp))))


plt.figure(figsize=(15,15))
plt.plot(omega_dig,band_mag_dig,label="Digital Bandstop Magnitude Response",color="navy")
plt.xlabel(r'$\Omega_BS$', fontsize=13, labelpad=0, loc='center')
plt.ylabel(r'$\left|{H_{\mathrm{digital,BSF}}}(j\Omega_BS)\right|$', fontsize=13, labelpad=0, rotation=0)
plt.title(r'Magnitude response', fontsize=14, pad=13)
plt.axvline(x=f_stop[0]*2*np.pi/samp_rate, c='b', ls='--',label=r'$\Omega_S1$')
#plt.axvline(x=Om_cL, c='g', ls='--')
plt.axvline(x=f_stop[1]*2*np.pi/samp_rate, c='r', ls='--',label=r'$\Omega_S2$')
plt.axvline(x=f_pass_1[1]*2*np.pi/samp_rate, c="turquoise", ls='--',label=r'$\Omega_P1$')
plt.axvline(x=f_pass_2[0]*2*np.pi/samp_rate, c="skyblue", ls='--',label=r'$\Omega_P2$')
plt.axhline(y=delta_s,color="green",ls='--',label="0.15")
plt.axhline(y=1-delta_p,color="black",ls='--',label="0.85")
plt.legend()
plt.show()

plt.figure(figsize=(15,15))
plt.plot(omega_dig,band_ang_dig,label="Digital Bandstop Phase Response",color="steelblue")
plt.xlabel("Frequency Response")
plt.ylabel("Phase")
plt.title("Phase Response")
plt.legend()
plt.show()

omega_dig_1=np.linspace(0,213,4000)

plt.figure(figsize=(15,15))
plt.plot(omega_dig_1,band_mag_dig,label="Digital Bandstop Magnitude Response",color="navy")
plt.xlabel(r'$\Omega_BS$', fontsize=13, labelpad=0, loc='center')
plt.ylabel(r'$\left|{H_{\mathrm{digital,BSF}}}(j\Omega_B)\right|$', fontsize=13, labelpad=0, rotation=0)
plt.title(r'Magnitude response', fontsize=14, pad=13)
plt.axvline(x=f_stop[0]*2*np.pi/samp_rate, c='b', ls='--',label=r'$\Omega_S1$')
#plt.axvline(x=Om_cL, c='g', ls='--')
plt.axvline(x=f_stop[1]*2*np.pi/samp_rate, c='r', ls='--',label=r'$\Omega_S2$')
plt.axvline(x=f_pass_1[1]*2*np.pi/samp_rate, c="turquoise", ls='--',label=r'$\Omega_P1$')
plt.axvline(x=f_pass_2[0]*2*np.pi/samp_rate, c="skyblue", ls='--',label=r'$\Omega_P2$')
plt.axhline(y=delta_s,color="green",ls='--',label="0.15")
plt.axhline(y=1-delta_p,color="black",ls='--',label="0.85")
plt.legend()
plt.show()

plt.figure(figsize=(15,15))
plt.plot(omega_dig_1,band_ang_dig,label="Digital Bandstop Phase Response",color="steelblue")
plt.xlabel("Frequency Response")
plt.ylabel("Phase")
plt.title("Phase Response")
plt.legend()
plt.show()