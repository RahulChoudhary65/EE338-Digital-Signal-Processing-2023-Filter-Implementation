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

N_min=22
Omega_0=0.48244782339320774
B=0.5106242138268346
Omega_c=1.023
t=Omega_c**(2*N_min)
coeff=[1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,t]
root_1=np.roots(coeff) 
#print(root_1)

omega_root=[]
n=len(root_1)
for i in range(n):
    if root_1[i].real<0:
        omega_root.append(root_1[i])
#print(omega_root)    

H_bp_dig=1
for i in range(len(omega_root)):
    H_bp_dig*=omega_root[i]*B*(s*s-1)/((s-1)**2+((s+1)**2)*(Omega_0)**2-B*(s*s-1)*omega_root[i])
#print(H_bp_dig.expand())  


total_zero=np.array([1.154920353716678j,
 -1.154920353716678j,
 2.156362195334811j,
 -2.156362195334811j])


pole_par=np.array([-0.0530+0.9946*1j ,-0.3468+0.5953*1j])
pole_full=[]
for i in range(2):
    pole_full.append(pole_par[i])
    pole_full.append(np.conj(pole_par[i]))
pole_full

H0=0.85 
H_bp_dig1=1
for i in total_zero:
    H_bp_dig1=H_bp_dig1*((s-1)**2+(Omega_0*(s+1))**2-i*B*(s**2-1))/(i*B*(s**2-1))
for j in pole_full:
    H_bp_dig1=H_bp_dig1*(j*B*(s**2-1))/((s-1)**2+(Omega_0*(s+1))**2-j*B*(s**2-1))
H_bp_dig1*=H0
H_bp_dig1.expand()



omega_dig=np.linspace(0,2*np.pi,3000)
band_mag_dig=[]
band_ang_dig=[]
band_mag=[]
band_ang=[]
for i in omega_dig:
    temp=H_bp_dig.subs(s,np.cos(i)+1j*np.sin(i)).expand()
    temp1=H_bp_dig1.subs(s,np.cos(i)+1j*np.sin(i)).expand()
    band_mag_dig.append(np.abs(complex(temp)))
    band_ang_dig.append(np.rad2deg(np.angle(complex(temp))))
    band_mag.append(np.abs(complex(temp1)))
    band_ang.append(np.rad2deg(np.angle(complex(temp1))))
#for Ohm in range(1, 6):
 #   temp = H_lp.subs(s, 1j*Ohm).expand()
  #  print(np.angle(complex(temp)))


plt.plot(omega_dig,band_mag_dig,label="IIR Butterworth Bandpass  Magnitude Response",color="navy")
plt.plot(omega_dig,band_mag,label="IIR Elliptic Bandpass Magnitude Response",color="lime")
plt.xlabel("Normalized Frequency Axis")
plt.axvline(x=2*np.pi*f_pass[0]/samp_rate, c='yellow', ls='--',label=r'$\Omega_{P1}$')
plt.axvline(x=2*np.pi*f_pass[1]/samp_rate, c='crimson', ls='--',label=r'$\Omega_{P2}$')
#plt.axvline(x=Om_cL, c='g', ls='--')
plt.axvline(x=2*np.pi*f_stop_1[1]/samp_rate, c='r', ls='--',label=r'$\Omega_{S1}$')
plt.axvline(x=2*np.pi*f_stop_2[0]/samp_rate, c='steelblue', ls='--',label=r'$\Omega_{S2}$')
plt.axhline(y=delta_s,color="green",ls='--',label="0.15")
plt.axhline(y=1-delta_p,color="black",ls='--',label="0.85")
plt.axhline(y=1,color="brown",ls='--',label="1")
plt.ylabel("Magnitude of Normalized Digital Filter")
plt.title("Comparison Between Digital Butterworth and Elliptic Normalized Bandpass Magnitude Response")
plt.legend()
plt.show()

plt.plot(omega_dig,band_ang_dig,label="IIR Butterworth Bandpass Phase Response",color="red")
plt.plot(omega_dig,band_ang,label="IIR Elliptic Bandpass Phase Response",color="navy")
plt.xlabel("Normalized Frequency Axis")
plt.ylabel("Phase Response ")
plt.title("Comparison Between Digital Butterworth and Elliptic Normalized Bandpass Phase Response")
plt.legend()
plt.show()

omega_dig_1=np.linspace(0,600,3000)



plt.plot(omega_dig_1,band_mag_dig,label="IIR Butterworth Bandpass  Magnitude Response",color="navy")
plt.plot(omega_dig_1,band_mag,label="IIR Elliptic Bandpass Magnitude Response",color="lime")
plt.xlabel("Un-Normalized Frequency Axis")
plt.axvline(x=f_pass[0], c='yellow', ls='--',label=r'$\Omega_{P1}$')
plt.axvline(x=f_pass[1], c='crimson', ls='--',label=r'$\Omega_{P2}$')
#plt.axvline(x=Om_cL, c='g', ls='--')
plt.axvline(x=f_stop_1[1], c='r', ls='--',label=r'$\Omega_{S1}$')
plt.axvline(x=f_stop_2[0], c='steelblue', ls='--',label=r'$\Omega_{S2}$')
plt.axhline(y=delta_s,color="green",ls='--',label="0.15")
plt.axhline(y=1-delta_p,color="black",ls='--',label="0.85")
plt.axhline(y=1,color="brown",ls='--',label="1")
plt.ylabel("Magnitude of Un-Normalized Digital Filter")
plt.title("Comparison Between Digital Butterworth and Elliptic Un-Normalized Bandpass Magnitude Response")
plt.legend()
plt.show()

plt.plot(omega_dig_1,band_ang_dig,label="IIR Butterworth Bandpass Phase Response",color="red")
plt.plot(omega_dig_1,band_ang,label="IIR Elliptic Bandpass Phase Response",color="navy")
plt.xlabel("Un-Normalized Frequency Axis")
plt.ylabel("Phase Response ")
plt.title("Comparison Between Digital Butterworth and Elliptic Un-Normalized Bandpass Phase Response")
plt.legend()
plt.show()


