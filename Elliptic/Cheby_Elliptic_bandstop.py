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



total_zero=np.array([1.3347639451960474j, -1.3347639451960474j])

pole_par=np.array([-0.1296 + 0.9881*1j])
pole_full=[]
for i in range(1):
    pole_full.append(pole_par[i])
    pole_full.append(np.conj(pole_par[i]))
pole_full 
pa0=-0.5859

H_bs_dig1=1
for i in total_zero:
    H_bs_dig1=H_bs_dig1*(B*(s**2-1)-i*((s-1)**2+(Omega_0*(s+1))**2))/(i*((s-1)**2+(Omega_0*(s+1))**2))
for j in pole_full:
    H_bs_dig1=H_bs_dig1*j*((s-1)**2+(Omega_0*(s+1))**2)/(B*(s**2-1)-j*((s-1)**2+(Omega_0*(s+1))**2))
#np.abs(complex(H_lp.subs(s,1j))) 
H_bs_dig1=H_bs_dig1*pa0*((s-1)**2+(Omega_0*(s+1))**2)/(B*(s**2-1)-pa0*((s-1)**2+(Omega_0*(s+1))**2))
print(H_bs_dig1.expand())



omega_dig=np.linspace(0,2*np.pi,3000)
band_mag_dig=[]
band_ang_dig=[]
band_mag=[]
band_ang=[]
for i in omega_dig:
    temp=H_bs_dig.subs(s,np.cos(i)+1j*np.sin(i)).expand()
    temp1=H_bs_dig1.subs(s,np.cos(i)+1j*np.sin(i)).expand()
    band_mag_dig.append(np.abs(complex(temp)))
    band_ang_dig.append(np.rad2deg(np.angle(complex(temp))))
    band_mag.append(np.abs(complex(temp1)))
    band_ang.append(np.rad2deg(np.angle(complex(temp1))))
#for Ohm in range(1, 6):
 #   temp = H_lp.subs(s, 1j*Ohm).expand()
  #  print(np.angle(complex(temp)))


plt.plot(omega_dig,band_mag_dig,label="IIR Chebyshev Bandstop  Magnitude Response",color="navy")
plt.plot(omega_dig,band_mag,label="IIR Elliptic Bandstop Magnitude Response",color="lime")
plt.xlabel("Normalized Frequency Axis")
plt.axvline(x=2*np.pi*f_pass_1[1]/samp_rate, c='yellow', ls='--',label=r'$\Omega_{P1}$')
plt.axvline(x=2*np.pi*f_pass_2[0]/samp_rate, c='crimson', ls='--',label=r'$\Omega_{P2}$')
#plt.axvline(x=Om_cL, c='g', ls='--')
plt.axvline(x=2*np.pi*f_stop[0]/samp_rate, c='r', ls='--',label=r'$\Omega_{S1}$')
plt.axvline(x=2*np.pi*f_stop[1]/samp_rate, c='steelblue', ls='--',label=r'$\Omega_{S2}$')
plt.axhline(y=delta_s,color="green",ls='--',label="0.15")
plt.axhline(y=1-delta_p,color="black",ls='--',label="0.85")
plt.axhline(y=1,color="brown",ls='--',label="1")
plt.ylabel("Magnitude of Normalized Digital Filter")
plt.title("Comparison Between Digital Chebyshev and Elliptic Normalized Bandstop Magnitude Response")
plt.legend()
plt.show()

plt.plot(omega_dig,band_ang_dig,label="IIR Chebyshev Bandstop Phase Response",color="red")
plt.plot(omega_dig,band_ang,label="IIR Elliptic Bandstop Phase Response",color="navy")
plt.xlabel("Normalized Frequency Axis")
plt.ylabel("Phase Response ")
plt.title("Comparison Between Digital Chebyshev and Elliptic Normalized Bandstop Phase Response")
plt.legend()
plt.show()

omega_dig_1=np.linspace(0,425,3000)



plt.plot(omega_dig_1,band_mag_dig,label="IIR Chebyshev Bandstop  Magnitude Response",color="navy")
plt.plot(omega_dig_1,band_mag,label="IIR Elliptic Bandstop Magnitude Response",color="lime")
plt.xlabel("Un-Normalized Frequency Axis")
plt.axvline(x=f_pass_1[1], c='yellow', ls='--',label=r'$\Omega_{P1}$')
plt.axvline(x=f_pass_2[0], c='crimson', ls='--',label=r'$\Omega_{P2}$')
#plt.axvline(x=Om_cL, c='g', ls='--')
plt.axvline(x=f_stop[0], c='r', ls='--',label=r'$\Omega_{S1}$')
plt.axvline(x=f_stop[1], c='steelblue', ls='--',label=r'$\Omega_{S2}$')
plt.axhline(y=delta_s,color="green",ls='--',label="0.15")
plt.axhline(y=1-delta_p,color="black",ls='--',label="0.85")
plt.axhline(y=1,color="brown",ls='--',label="1")
plt.ylabel("Magnitude of Un-Normalized Digital Filter")
plt.title("Comparison Between Digital Chebyshev and Elliptic Un-Normalized Bandstop Magnitude Response")
plt.legend()
plt.show()

plt.plot(omega_dig_1,band_ang_dig,label="IIR Chebyshev Bandstop Phase Response",color="red")
plt.plot(omega_dig_1,band_ang,label="IIR Elliptic Bandstop Phase Response",color="navy")
plt.xlabel("Un-Normalized Frequency Axis")
plt.ylabel("Phase Response ")
plt.title("Comparison Between Digital Chebyshev and Elliptic Un-Normalized Bandstop Phase Response")
plt.legend()
plt.show()

