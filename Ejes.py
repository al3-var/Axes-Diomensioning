# -*- coding: utf-8 -*-
"""
Created on Thu May 22 13:55:24 2025

@author: al3_v
"""

import numpy as np
import matplotlib.pyplot as plt
import math
from mpl_toolkits.mplot3d.art3d import pathpatch_2d_to_3d
from matplotlib.patches import FancyArrowPatch



def func_sing(x,a,b):
    if x<a:
        y=0
    else:
        y=(x-a)**b
    return y
                
def V_M(R1,xR1,R2,xR2,X,F1,xF1,F2,xF2,unidades):
    if unidades=='mm':
        X=X/1000
        xF1=xF1/1000
        xF2=xF2/1000
        xR1=xR1/1000
        xR2=xR2/1000

    elif unidades=='cm':
        X=X/100
        xF1=xF1/100
        xF2=xF2/100
        xR1=xR1/100
        xR2=xR2/100
        
        
    # X=np.arange(0,xf+dx,dx)
    V=np.zeros(len(X))
    M=np.zeros(len(X))
    for i in range(len(X)):
        V[i]=R1*func_sing(X[i],xR1,0)+F1*func_sing(X[i],xF1,0)+F2*func_sing(X[i],xF2,0)+R2*func_sing(X[i],xR2,0)
        M[i]=R1*func_sing(X[i],xR1,1)+F1*func_sing(X[i],xF1,1)+F2*func_sing(X[i],xF2,1)+R2*func_sing(X[i],xR2,1)
    
    # if unidades=='mm':
    #     X=X*1000
    # elif unidades=='cm':
    #     X=X*100
        
    return V,M

def Tresca(n,Sy,M,T):
    d=((32*n/(np.pi*Sy))*np.sqrt(M**2+T**2))**(1/3)
    return d
    
def Von_Mises(n,Sy,M,T):
    d=((16*n/(np.pi*Sy))*np.sqrt(4*M**2+3*T**2))**(1/3)#d=((16*n/(np.pi*Sy))*np.sqrt(3*M**2+2*T**2+np.sqrt(M**2+T**2)))**(1/3)
    return d

def Sigma(x,M,D):
    s=(32*M)/(np.pi*D**3)
    return s
    
def Tau(x,T,D):
    t=(16*T)/(np.pi*D**3)
    return t


def lbf_to_N(x):
    y=x*4.448
    return y

def Mpa_to_ksi(Sut,unidades):
    if unidades=='SI':
        Sut=Sut/(6895*1e3)
    if unidades=='I':
        Sut=Sut/1e3
    return Sut

def sign(x):
    return math.copysign(1, x)


def plotter_VM(X,Va,Vb,Ma,Mb,Tc,x_1,x_2,x_3,x_4,eje,unidades):
    if unidades=='SI':
        Longitud='mm'
        Fuerza='N'
        Momento='N.m'
    elif unidades=='I':
        Longitud='in'
        Fuerza='lb'
        Momento='lb.in'
        
    fig, axs = plt.subplots(3, 1, figsize=(10, 8))  # 2 filas, 1 columna
    # Primer subplot: Fuerza Cortante
    fig.suptitle('Eje %i'%eje, fontsize=10)
    axs[0].plot(X, Va, 'b-', label='$V_Y$')
    axs[0].plot(X, Vb, 'g-', label='$V_Z$')
    axs[0].axvline(x=x_1, ymax=500, linestyle=':', color='k')
    axs[0].axvline(x=x_2, ymax=500, linestyle=':', color='k')
    axs[0].axvline(x=x_3, ymax=500, linestyle=':', color='k')
    axs[0].axvline(x=x_4, ymax=500, linestyle=':', color='k')
    axs[0].set_title('Fuerza Cortante')
    axs[0].set_xlabel(f'x [{Longitud}]')
    axs[0].set_ylabel(f'V [{Fuerza}]')
    axs[0].grid(True)
    axs[0].legend(bbox_to_anchor=(1.005, 1))
    # Segundo subplot: Momentos
    axs[1].plot(X, Ma, 'b-', label='$M_Y$')
    axs[1].plot(X, Mb, 'g-', label='$M_Z$')
    axs[1].axvline(x=x_1, ymax=500, linestyle=':', color='k')
    axs[1].axvline(x=x_2, ymax=500, linestyle=':', color='k')
    axs[1].axvline(x=x_3, ymax=500, linestyle=':', color='k')
    axs[1].axvline(x=x_4, ymax=500, linestyle=':', color='k')
    axs[1].set_title('Momento Flector')
    axs[1].set_xlabel(f'x [{Longitud}]')
    axs[1].set_ylabel(f'M [{Momento}]')
    axs[1].grid(True)
    axs[1].legend(bbox_to_anchor=(1.005, 1))
    
    axs[2].plot(X,Tc,'r',label='$T_x$')
    axs[2].axvline(x=x_1, ymax=500, linestyle=':', color='k')
    axs[2].axvline(x=x_2, ymax=500, linestyle=':', color='k')
    axs[2].axvline(x=x_3, ymax=500, linestyle=':', color='k')
    axs[2].axvline(x=x_4, ymax=500, linestyle=':', color='k')
    axs[2].set_title('Momento Torsor')
    axs[2].set_xlabel(f'x [{Longitud}]')
    axs[2].set_ylabel(f'M [{Momento}]')
    axs[2].grid(True)
    axs[2].legend(bbox_to_anchor=(1.005, 1))
    plt.tight_layout()
    plt.show()
    
def Diametros(Sy,X,M,T,n,XE,eje,Material,unidades):
    if unidades=='SI':
        Longitud='mm'
        Fuerza='N'
        Momento='N.m'
    elif unidades=='I':
        Longitud='in'
        Fuerza='lb'
        Momento='lb.in'
        
    # Estilos por criterio
    estilos_criterio = {
        'Tresca': ':',
        'Von Mises': '--'
    }

    D_T = np.zeros((len(X),len(Sy)))
    D_VM = np.zeros((len(X),len(Sy)))
    
    d_T=np.zeros((len(XE)-1,len(Sy)))
    d_VM=np.zeros((len(XE)-1,len(Sy)))
    for k in range(len(Sy)):
        fig, axs = plt.subplots(2, 1, figsize=(10, 8))
        
        
        fig.suptitle('Eje %i'%eje+f'\n Material-{Material[k]} \n F.S.= {n}', fontsize=10)
        # Inicializar matrices de resultados por material
        
        
        for i in range(len(X)):
            D_T[i,k] = Tresca(n, Sy[k], M[i], T[i])
            D_VM[i,k] = Von_Mises(n, Sy[k], M[i], T[i])
        
        # Graficar para el material k
        axs[0].plot(X, D_T[:,k]/2, linestyle=estilos_criterio['Tresca'], color='b',label=f'$D_{{TS}},\ n={n}$')
        axs[0].plot(X, -D_T[:,k]/2, linestyle=estilos_criterio['Tresca'], color='b')
        
        axs[1].plot(X, D_VM[:,k]/2, linestyle=estilos_criterio['Von Mises'], color='g',label=f'$D_{{VM}},\ n={n}$')
        axs[1].plot(X, -D_VM[:,k]/2, linestyle=estilos_criterio['Von Mises'], color='g')
        
        # axs[2].plot(X, D_T[:,k]/2, linestyle=estilos_criterio['Tresca'], color='b',label=f'$D_{{TS}},\ n={n}$')
        # axs[2].plot(X, -D_T[:,k]/2, linestyle=estilos_criterio['Tresca'], color='b')
        
        # axs[2].plot(X, D_VM[:,k]/2, linestyle=estilos_criterio['Von Mises'], color='g',label=f'$D_{{VM}},\ n={n}$')
        # axs[2].plot(X, -D_VM[:,k]/2, linestyle=estilos_criterio['Von Mises'], color='g')

        for ii in range(len(XE)-1):
            axs[0].axvline(x=XE[ii], linestyle=':', color='k')
            axs[1].axvline(x=XE[ii], linestyle=':', color='k')
                
            d_T[ii,k]=max(D_T[np.where(X == XE[ii])[0][0]:np.where(X == XE[ii+1])[0][0],k])
            axs[0].hlines(d_T[ii,k]/2,XE[ii],XE[ii+1],color='r',linewidth=1)
            axs[0].hlines(-d_T[ii,k]/2,XE[ii],XE[ii+1],color='r',linewidth=1)
            
                
            d_VM[ii,k]=max(D_VM[np.where(X == XE[ii])[0][0]:np.where(X == XE[ii+1])[0][0],k])
            axs[1].hlines(d_VM[ii,k]/2,XE[ii],XE[ii+1],color='r',linewidth=1)
            axs[1].hlines(-d_VM[ii,k]/2,XE[ii],XE[ii+1],color='r',linewidth=1)
            
        # plt.axvline(x=x_2, linestyle=':', color='k')
        # plt.axvline(x=x_3, linestyle=':', color='k')
        # plt.axvline(x=x_4, linestyle=':', color='k')

        # d_T[-1]=-d_T[-1]
        # d_VM[-1]=-d_VM[-1]
        # Detalles del gráfico
        
        axs[0].set_title('Tresca')
        axs[0].set_xlabel(f'x [{Longitud}]')
        axs[0].set_ylabel(f'R [{Longitud}]')
        #axs[0].set_yticks(d_T[:,k]/2)
        #axs[0].axis(ymin=np.min(-D_T/2)-1,ymax=np.max(D_T/2)+1)
        axs[0].grid(True)
        
        
        axs[1].set_title('Von Mises')
        axs[1].set_xlabel(f'x [{Longitud}]')
        axs[1].set_ylabel(f'R [{Longitud}]')
        #axs[1].set_yticks(np.linspace(np.min(-D_VM/2),np.max(D_VM/2),6))
        #axs[1].set_yticks(d_VM[:,k]/2)
        #axs[1].axis(ymin=np.min(-D_VM/2)-1,ymax=np.max(D_VM/2)+1)
        axs[1].grid(True)

        
        # axs[2].legend(bbox_to_anchor=(1.005, 1))
        plt.tight_layout()
        plt.savefig(input())
        plt.show()
        
    return D_T,D_VM,d_T,d_VM


def Limte_fatiga(Sut,Acabado,D,T,Conf,unidades):
    if unidades=='SI':
        long='mm'
        if Mpa_to_ksi(Sut, unidades)>200e3:
            Se=1400e6
    elif unidades=='I':
        long='in'
        if Sut>200e3:
            Se=100e3
    
    if Mpa_to_ksi(Sut, unidades)<=200e3:
        Se=0.5*Sut    
        
    ka=k_a(Sut,Acabado,unidades) 
    kb_c=k_b(D,long) #k_b(1)
    kc=1    #Cargas Combinadas
    kd=1    #Para 250°C es 1 (según tabla)
    ke=0.702 #Conf=99.9%
    kf=1
    
    Se=Se*ka*kb_c*kc*kd*ke*kf #Límitete de resistencia a la fatiga
    print(Se)

    f_1=f(Sut)
    a=(f_1*Sut/1e6)**2/(Se/1e6)
    b=-(1/3)*np.log10((f_1*Sut)/Se)
    
    return Se,a,b
    
    
    
def k_a(Sut,a,unidad):
    if unidad=='SI':
        Sut=Sut/1e6
        if a=='E':
            ka=1.58*(Sut**-0.085)
        elif a=='HR':
            ka=4.51*(Sut**-0.265)
        elif a=='CD':
            ka=57.7*(Sut**-0.718)
        elif a=='F':
            ka=272*(Sut**-0.995)
    elif unidad=='I':
        Sut=Sut/1e3
        if a=='E':
            ka=1.34*(Sut**-0.085)
        elif a=='HR':
            ka=2.7*(Sut**-0.265)
        elif a=='CD':
            ka=14.4*(Sut**-0.718)
        elif a=='F':
            ka=39.9*(Sut**-0.995)
    return ka

def k_b(D,unidad):
    if unidad=='mm':
        de=0.37*D
        if de>=2.79 and de<=51:
            kb=1.24*de**-0.107
        elif de>51 and de<=254:
            kb=1.51*de**-0.157
    elif unidad=='in':
        de=0.37*D
        if de>=0.11 and de<=2:
            kb=0.879*de**-0.107
        elif de>2 and de<=10:
            kb=0.91*de**-0.157
    return kb    

def f(x):
    x=x/6.895e6
    if x<=70:
        return 0.9
    else:
        return 7*1e-6*x**2 - 0.0028*x + 1.055
    
def Neuber(Sut,a,unidades): 
    
        
    if a=='F':
        a_r=0.246-3.08e-3*Sut+1.51e-5*Sut**2-2.67e-8*Sut**3
    elif a=='T':
        a_r=0.19-2.51e-3*Sut+1.35e-5*Sut**2-2.67e-8*Sut**3
    return a_r    
    
    
def nf_Goodman(d,Se,Sut,Ma,Ta,Mm,Tm,r,Kt,Kts,unidades):
    a_f=Neuber(Sut,'F',unidades)
    a_c=Neuber(Sut,'T',unidades)
    
    q=1/(1+a_f/np.sqrt(r))
    q_c=1/(1+a_c/np.sqrt(r))
    
    Kf=1+q*(Kt-1)
    Kfs=1+q_c*(Kts-1)
    
    n=(np.pi*d**3/16)*(Se*Sut/(Sut*np.sqrt(4*(Kf*Ma)**2+3*(Kfs*Ta)**2)+(Se*np.sqrt(4*(Kt*Mm)**2+3*(Kts*Tm)**2))))
    
    return Kf,Kfs,n
#%%
L1=190;           #Distancia AB [mm]
L2=220;           #Distancia BC [mm]
         #Distancia CD [mm]
#LDE=40;           #Distancia DE [mm]
#L=LAB+LBC+LCD+LDE; #Longitud total del eje [mm]

P=7500;vel_ang=885; #W y rpm
T_in=30*P/(np.pi*vel_ang)
ap=np.deg2rad(20)

r_P1=280/2e3 #radio engranaje 1
r_P2=125/2e3 #radio engranaje 2
r_E1=63.8/2e3 #radio engranaje 3
r_E2=383/2e3 #radio engranaje 4


#%%

# Coordenadas de los puntos de elementos sobre el eje
xA=0;xP1=60;xE1=130;xB=180;             

xC=0;xE2=75;xP2=135;xD=210;

         
#Eje 1
Fy_P1=T_in/r_P1
Ft_E1=T_in/r_E1
Fr_E1=Ft_E1*np.tan(ap)

Bz=-Ft_E1*xE1/xB
By=(Fr_E1*xE1-Fy_P1*xP1)/xB

Ay=Fr_E1-By-Fy_P1
Az=-Ft_E1-Bz


#Eje 2
T_in2=T_in*r_E2/r_E1

Ft_E2=T_in2/r_E2
Fr_E2=Ft_E2*np.tan(ap)
Fy_P2=T_in2/r_P2

Dz=(Ft_E2*xE2)/xD
Dy=-(Fy_P2*xP2+Fr_E2*xE2)/xD

Cy=-Fr_E2-Fy_P2-Dy
Cz=Ft_E2-Dz


#%%
# # Datos de posiciones de cambio de sección y radios (simulados)
# secciones = {
#     'A': (0, 0.2),
#     'B': (LAB, 0.2),
#     'C': (LAB+LBC, 0.2),
#     'D': (LAB+LBC+LCD, 0.2),
#     'E': (L, 0.2)
# }

# # Fuerzas: (posición_x, dirección_y, dirección_z, magnitud, etiqueta)
# fuerzas = [
#     (0, 1, 0, 0.1, 'Ay'),
#     (0, 0, 1, 0.1, 'Az'),
#     (x2, 0, sign(F1[-1]), 0.1, '$F1_{z1}$'),
#     (x2, sign(F1[1]), 0, 0.1, '$F1_{y}$'),
#     (x3, sign(F2[1]), 0, 0.1, '$F2_y$'),
#     (x3, 0, sign(F2[-1]), 0.1, '$F2_z$'),
#     (L, 1, 0, 0.1, 'Dy'),
#     (L, 0, 1, 0.1, 'Dz')
# ]

# # Momentos torsores: (x, dirección (+1/-1), magnitud, etiqueta)
# momentos = [
#     (x2,sign(T_1), 10, 'T_1'),
#     (x3,sign(T_2), 10, 'T_2'),
# ]

# # Crear figura y eje 3D
# fig = plt.figure(figsize=(12, 7))
# ax = fig.add_subplot(111, projection='3d')
# ax.set_title('Eje', fontsize=14)

# # Dibujar el eje como cilindros de diferentes radios
# points = list(secciones.items())
# for i in range(len(points) - 1):
#     X1, r1 = points[i][1]
#     X2, r2 = points[i + 1][1]
#     r_avg = (r1 + r2) / 2
#     ax.plot([X1, X2], [0, 0], [0, 0], color='black', linewidth=10 * r_avg)

# # Marcar puntos de sección
# for letra, (X, _) in secciones.items():
#     ax.text(X, 0, -0.03, letra, fontsize=12, ha='center')

# # Dibujar las fuerzas como vectores 3D
# for X, dy, dz, mag, etiqueta in fuerzas:
#     ax.quiver(X, 0, 0, 0, dy, dz, length=0.05, normalize=True, color='red')
#     ax.text(X, dy*0.05, dz*0.05, etiqueta, color='red', fontsize=10)

# # Función para dibujar flecha curva 3D (torsores)
# def dibujar_flecha_torsor(ax, x_pos, sentido, etiqueta, radio=0.015, angulo_ini=0, color='blue'):
#     # Crea un arco circular en el plano YZ
#     theta = np.linspace(angulo_ini, angulo_ini + sentido * np.pi / 1.5, 100)
#     y = radio * np.cos(theta)
#     z = radio * np.sin(theta)
#     x = np.ones_like(y) * x_pos

#     # Dibujar la curva como línea (opcional)
#     ax.plot(x, y, z, color=color)

#     # Agrega flecha curva con FancyArrowPatch
#     # Posición final para la punta
#     yf, zf = y[-1], z[-1]
#     flecha = FancyArrowPatch(
#         posA=(y[-2], z[-2]),
#         posB=(yf, zf),
#         connectionstyle="arc3,rad=0.3",
#         arrowstyle='->',
#         mutation_scale=15,
#         color=color
#     )
#     ax.add_patch(flecha)
#     pathpatch_2d_to_3d(flecha, zdir='x', z=x_pos)

#     # Etiqueta
#     ax.text(x_pos, y[int(len(y)/2)], z[int(len(z)/2)] + 0.005, etiqueta, color=color, fontsize=10)

# # Dibujar momentos torsores como flechas curvas en eje X
# for X, direccion, mag, etiqueta in momentos:
#     sentido = 1 if direccion > 0 else -1
#     dibujar_flecha_torsor(ax, x_pos=X, sentido=sentido, etiqueta=etiqueta)


# # Invertir el eje X
# ax.set_xlim(L, 0)
# ax.set_ylim(-0.1, 0.1)
# ax.set_zlim(-0.1, 0.1)
# ax.set_xlabel('Eje X (mm)')
# #ax.set_ylabel('Eje Y')
# #ax.set_zlabel('Eje Z')
# ax.view_init(elev=25, azim=60)

# plt.tight_layout()
# plt.show()
#%% Fuerzas internas
dx=0.01
x1=np.arange(0,L1+dx,dx)
x2=np.arange(0,L2+dx,dx)
#x3=np.arange(0,L3+dx,dx)



#Eje 1
[Vy1,Mz1]=V_M(Ay,xA,By,xB,x1,Fy_P1,xP1,-Fr_E1,xE1,'mm')
[Vz1,My1]=V_M(Az,xA,Bz,xB,x1,Ft_E1,xE1,0,0,'mm')
Tx1=T_in*np.ones(len(x1))*np.heaviside((x1-xP1),1)-T_in*np.ones(len(x1))*np.heaviside((x1-xE1),1)
MR1=np.sqrt(My1**2+Mz1**2)

# i_xA=np.where(x1 == xA)[0][0]
# i_xB=np.where(x1 == xB)[0][0]
# i_xE1=np.where(x1 == xE1)[0][0]


#Eje 2
[Vy2,Mz2]=V_M(Cy,xC,Dy,xD,x2,Fy_P2,xP2,Fr_E2,xE2,'mm')
[Vz2,My2]=V_M(Cz,xC,Dz,xD,x2,-Ft_E2,xE2,0,0,'mm')
Tx2=-T_in2*np.ones(len(x2))*np.heaviside((x2-xE2),1)+T_in2*np.ones(len(x2))*np.heaviside((x2-xP2),1)
MR2=np.sqrt(My2**2+Mz2**2)

# i_xC=np.where(x2 == xC)[0][0]
# i_xD=np.where(x2 == xD)[0][0]
# i_xE2=np.where(x2 == xE2)[0][0]
# i_xE3=np.where(x2 == xE3)[0][0]

#Eje 2
# [Vy3,Mz3]=V_M(Ey,xE,Fy,xF,x2,Fr_E4,xE4,0,0,'mm')
# [Vz3,My3]=V_M(Ez,xE,Fz,xF,x2,-Ft_E4,xE4,0,0,'mm')
# Tx3=T_in3*np.ones(len(x3))*np.heaviside((x3-xE4),1)#-T_in3*np.ones(len(x1))*np.heaviside((x1-xE3),1)
# MR3=np.sqrt(My3**2+Mz3**2)

# i_xE=np.where(x3 == xE)[0][0]
# i_xF=np.where(x3 == xF)[0][0]
# i_xE4=np.where(x3 == xE4)[0][0]

# MR=np.sqrt(My**2+Mz**2)

# cambios_seccion=[]
# for ii in range(len(x)):
#     if x[ii]==LAB:
#         cambios_seccion.append(ii)
#     elif x[ii]==LAB+LBC:
#         cambios_seccion.append(ii) 
#     elif x[ii]==LAB+LBC+LCD:
#         cambios_seccion.append(ii) 
#%% Graficar lo anterior

plotter_VM(x1, Vy1, Vz1, My1, Mz1, Tx1, xA, xP1, xE1, xB,1,'SI')
plotter_VM(x2, Vy2, Vz2, My2, Mz2, Tx2, xC, xE2, xP2, xD,2,'SI')
#plotter_VM(x3, Vy3, Vz3, My3, Mz3, Tx3, xE, xE4, xF, 0,3,'I')


#%%Materiales

#n = [1.5]  # factores de seguridad
Material = ['AISI/SAE 1045']
Sut = [625e6]  # Unidades básicas de presión (Pa o Psi)
Sy = [530e6]   # Unidades básicas de presión (Pa o Psi)
A=['HR'] #E (esmerilado), HR (hot rolled), CD (cold rolled), F (forjado)

#%%
# Colores por valor de n

[D1_T,D1_VM,d1_T,d1_VM]=Diametros(Sy, x1, MR1, Tx1, 1.5, [xA,xP1,xE1,xB,L1],1,Material,'SI')
[D2_T,D2_VM,d2_T,d2_VM]=Diametros(Sy, x2, MR2, Tx2, 1.5, [xC,xE2,xP2,xD,L2],2,Material,'SI')
#[D3_T,D3_VM,d3_T,d3_VM]=Diametros(Sy, x3, MR3, Tx3, 1.5, [xE,xE4,xF],3,Material,'I')


#%%
# D1=20/1000 #m
# D2=26/1000 #m
# D3=36/1000 #m
# D4=25/1000


# sigma1=np.zeros(len(x))
# tau1=np.zeros(len(x))
# for i in range(len(x)):
#     if x[i]<LAB:
#         sigma[1i]=Sigma(x[i],MR[i],D1)
#         tau1[i]=Tau(x[i],MR[i],D1)
#     elif x[i]>=LAB and x[i]<LAB+LBC:
#         sigma1[i]=Sigma(x[i],MR[i],D2)
#         tau1[i]=Tau(x[i],MR[i],D2)
#     elif x1[i]>=LAB+LBC and x[i]<LAB+LBC+LCD:
#         sigma1[i]=Sigma(x[i],MR[i],D3)
#         tau[i]=Tau(x[i],MR[i],D3)
#     else:
#         sigma[i]=Sigma(x[i],MR[i],D4)
#         tau[i]=Tau(x[i],MR[i],D4)

# sigma_TA=np.sqrt(sigma**2+3*tau**2)
# sigma_TM=np.zeros(len(sigma_TA))
# plt.plot(x,sigma_TA/1e6,'g',label='$\sigma_{Ta}$')
# plt.plot(x,sigma/1e6,'k',label='$\sigma$')
# plt.plot(x,tau/1e6,'r',label='$\\tau$')
# plt.axvline(x=LAB,ymax=500,linestyle=':',color='k')
# plt.axvline(x=LAB+LBC,ymax=500,linestyle=':',color='k')
# plt.axvline(x=LAB+LBC+LCD,ymax=500,linestyle=':',color='k')
# plt.axvline(x=x2,ymax=500,linestyle=':',color='c')
# plt.axvline(x=x3,ymax=500,linestyle=':',color='c')
# plt.title('Esfuerzos Equivalente')
# plt.xlabel('x [m]')
# plt.ylabel('Esfuerzo [MPa]')
# plt.grid(True)
# plt.legend(loc='upper right')
# plt.show()

# plt.axvline(x=LAB,ymax=500,linestyle=':',color='k')
# plt.axvline(x=LAB+LBC,ymax=500,linestyle=':',color='k')
# plt.axvline(x=LAB+LBC+LCD,ymax=500,linestyle=':',color='k')
# plt.axvline(x=x2,ymax=500,linestyle=':',color='c')
# plt.axvline(x=x3,ymax=500,linestyle=':',color='c')
# plt.title('Esfuerzos internos')
# plt.xlabel('x [m]')
# plt.ylabel('Esfuerzo [MPa]')
# plt.grid(True)
# plt.legend(loc='upper right')
# plt.show()

#%%
mat=0 #0 1 2 depende de la posición del Sut en la sección de materiales
Se1=[i * 0.5 for i in Sut]
ka=k_a(Sut[mat],A[mat],'I')  
kb_c=k_b(1,'in') #k_b(1)
kc=1    #Cargas Combinadas
kd=1    #Para 250°C es 1 (según tabla)
ke=0.702 #Conf=99%
kf=1

Se=Se1[mat]*ka*kb_c*kc*kd*ke*kf #Límitete de resistencia a la fatiga
print(Se)


f_1=f(Sut[mat]) 
a=(f_1*Sut[mat]/1e6)**2/(Se/1e6)
b=-(1/3)*np.log10((f_1*Sut[mat])/Se)




#%%
N=np.arange(1,10e7,10e2)
Sf=np.zeros(len(N))

Sf = np.zeros_like(N)

# Tramo 1: N < 1e3
idx1 = N < 1e3
logN1 = np.log10(N[idx1])
Sf[idx1] = Sut[mat] + (f_1 * Sut[mat] - Sut[mat]) * (logN1 / 3)

# Tramo 2: 1e3 <= N <= 1e6
idx2 = (N >= 1e3) & (N <= 1e6)
logN2 = np.log10(N[idx2])
# Recta entre (log10(1e3), f*Sut) y (log10(1e6), Se)
m = (Se - f_1 * Sut[mat]) / (6 - 3)
Sf[idx2] = f_1 *Sut[mat] + m * (logN2 - 3)

# Tramo 3: N > 1e6
idx3 = N > 1e6
Sf[idx3] = Se



nf_Goodman=1/((sigma_TA[1:-1]/Se)+(sigma_TM[1:-1]/Sut[mat]))
#nf_Gerber=(sigma_TA[1:-1]/(2*Se))*((Sut[mat]/sigma_TM[1:-1])**2)*(np.sqrt(1+((2*sigma_TM[1:-1]*Se)/(Sut[mat]*sigma_TA[1:-1]))**2)-1)
nf_Soderberg=1/((sigma_TA[1:-1]/Se)+(sigma_TM[1:-1]/Sy[mat]))
nf_ASME=np.sqrt(1/((sigma_TA[1:-1]/Se)+(sigma_TM[1:-1]/Sut[mat])))  



# plt.plot(x[1:-1],nf_Goodman,'g--',label='Goodman')
# plt.plot(x[1:-1],nf_Gerber,'b--',label='Gerber')
# #plt.xlim(10,190)
# plt.ylim(0,10)
# plt.grid(True)
# plt.legend()
# plt.show()

Sigma_M=[sigma_TM[cambios_seccion[0]-2],sigma_TM[cambios_seccion[1]-1],sigma_TM[cambios_seccion[2]]]
Sigma_A=[np.max(sigma_TA[0:cambios_seccion[0]]),np.max(sigma_TA[cambios_seccion[0]+1:cambios_seccion[1]]),np.max(sigma_TA[cambios_seccion[1]+1:-1])]

Goodman=[np.min(nf_Goodman[0:cambios_seccion[0]]),np.min(nf_Goodman[cambios_seccion[0]+1:cambios_seccion[1]]),np.min(nf_Goodman[cambios_seccion[1]+1:-1])]
#Gerber=[np.min(nf_Gerber[0:cambios_seccion[0]]),np.min(nf_Gerber[cambios_seccion[0]+1:cambios_seccion[1]]),np.min(nf_Gerber[cambios_seccion[1]+1:-1])]
Soderberg=[np.min(nf_Soderberg[0:cambios_seccion[0]]),np.min(nf_Soderberg[cambios_seccion[0]+1:cambios_seccion[1]]),np.min(nf_Soderberg[cambios_seccion[1]+1:-1])]
ASME=[np.min(nf_ASME[0:cambios_seccion[0]]),np.min(nf_ASME[cambios_seccion[0]+1:cambios_seccion[1]]),np.min(nf_ASME[cambios_seccion[1]+1:-1])]

print('Goodman:',Goodman)
print('Soderberg:',Soderberg)
print('ASME:',ASME)

# Gráfica
plt.figure(figsize=(10, 6))
plt.plot(N, Sf / 1e6, 'k', label='Curva de fatiga')
#plt.axhline(Sut[0] / 1e6, color='gray', linestyle=':', label='$S_{ut}$')
#plt.axhline(Se / 1e6, color='green', linestyle=':', label='$S_e$')
plt.axhline(Sigma_A[0] / 1e6, color='#19cfcc',linestyle='--',label='B')
plt.axhline(Sigma_A[1] / 1e6, color='#a37b1d',linestyle='--',label='C')
plt.axhline(Sigma_A[2] / 1e6, color='#601da3',linestyle='--',label='D')
plt.axvline(1e3, color='gray', linestyle=':')
plt.axvline(1e6, color='gray', linestyle=':')

plt.xscale('log')
plt.xlabel('Número de ciclos $N$')
plt.ylabel('$S_f$ [MPa]')
plt.title(f'Resistencia a la fatiga - {Material[mat]}')
plt.xlim(1,N[-1])
plt.ylim(0,(Sut[mat]/1e6)+10)
plt.grid(True, which='major')
plt.legend(loc='upper right')
plt.tight_layout()
plt.show()


#%%
Sm = np.linspace(0, Sut[mat], 500)
Sa_goodman = Se * (1 - Sm / Sut[mat])  # Recta
Sa_gerber = Se * (1 - (Sm / Sut[mat])**2)  # Parábola
Sa_soderberg = Se * (1 - Sm / Sy[mat])
Sa_ASME= Se * np.sqrt(1 - (Sm / Sy[mat])**2)


Sa_y=Sy[mat]*(1-Sm/Sy[mat])
Sa_ut=Sut[mat]*(1-Sm/Sut[mat])
# Gráfica
plt.figure(figsize=(8, 6))
plt.plot(Sm / 1e6, Sa_goodman / 1e6, 'r--', label='Goodman')
plt.plot(Sm / 1e6, Sa_gerber / 1e6, 'b-', label='Gerber')
plt.plot(Sm/1e6, Sa_ASME/1e6, 'g-.', label='ASME Elíptico')
plt.plot(Sm/1e6, Sa_soderberg/1e6, 'k-.', label='Soderberg')
plt.plot(Sm / 1e6, Sa_y / 1e6, ':', label='Línea de Fluencia')
plt.plot(Sm / 1e6, Sa_ut / 1e6, 'm:', label='Línea de Rotura')
plt.scatter(0,Sigma_A[0]/1e6,marker='o',color='#19cfcc',linewidth=5,label='B')
plt.scatter(0,Sigma_A[1]/1e6,marker='o',color='#a37b1d',linewidth=5,label='C')
plt.scatter(0,Sigma_A[2]/1e6,marker='o',color='#601da3',linewidth=5,label='D')
plt.axhline(Se / 1e6, color='gray', linestyle=':')
plt.axvline(Sut[mat] / 1e6, color='gray', linestyle=':')

# Formato
plt.xlabel('Esfuerzo medio $S_m$ [MPa]')
plt.ylabel('Esfuerzo alternante $S_a$ [MPa]')
plt.title(f'Teorías de Falla \n Material: {Material[mat]} \n Diámetros: {D1*1000},{D2*1000},{D3*1000},{D4*1000} mm')
plt.grid(True)
plt.legend(loc='upper right')
plt.xlim(0, Sut[mat] / 1e6 * 1.05)
plt.ylim(0, Sut[mat] / 1e6 * 1.2)
plt.tight_layout()
plt.show()

#%%
V=LAB*(np.pi*((D1*1000)**2)/4)+LBC*(np.pi*((D2*1000)**2)/4)+LCD*(np.pi*((D3*1000)**2)/4)+LDE*(np.pi*((D4*1000)**2)/4)
print('Volumen: %1.3f'%V+' m^3')


# #plt.plot(x,sigma/1e6,'k',label='$\sigma$')
# #plt.plot(x,tau/1e6,'r',label='$\\tau$')
# plt.plot(x,sigma_TM/1e6,'b',label='$\sigma_{Tm}$')
#%%
