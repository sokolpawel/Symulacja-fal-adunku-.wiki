Welcome to the Symulacja-fal-adunku- wiki!
from cProfile import label
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import simps
import scipy.integrate as spi
V_1 =1
V_2=4
g =1 #int(input("Wprowadz funkcje WBL:"))
w =float(3.63) #int(input("Podaj energie atomow:"))
N = 20 #int(input("Podaj liczbe atomow:"))
Ed =float(-8)# float(input("Podaj dolny limit energii:"))
Eg = float(8)#float("Podaj gorny limit energii:"))
h =float(0.001)#float(input("Podaj rozmiar kroku:"))
# wierzcho�ek E0 +-V. Dla 3 atom�w wierezcho�ek e0 +- sqrt2*V
energies = np.arange(Ed, Eg, h)
matrices = [(np.eye(N,N,0,complex)*(e-w+0.01j))  for e in energies ]

for matrix in matrices:
    for i in range(N):       
       if i % 2 == 0:
           if i > 0:
              matrix[i][i-1] = -V_2             
           if i+1<N:
              matrix[i][i+1] = -V_1
       if i % 2 == 1:
           matrix[i][i-1] = -V_1
           if i+1<N:
                    matrix[i][i+1] =-V_2
for matrix in matrices:
    matrix[0][0] += ((1j)*g)/2
    matrix[-1][-1] += ((1j)*g)/2

inverse_matrixes= np.empty(len(matrices), dtype=object)
for i, matrix in enumerate(matrices):
   
    if np.linalg.matrix_rank(matrix) == N:
        inverse_matrix = np.linalg.inv(matrix)
       
        inverse_matrixes[i]=inverse_matrix
LDOS_lists=[]
for i in range(N):
  #  print("atom",i)
    atom_LDOS=[]
    for j,inv_matrix in enumerate(inverse_matrixes):
       
   
        #print("energies",j,inv_matrix[i][i])
        el=inv_matrix[i][i]
        ldos_value=(-1/np.pi)*el.imag
        atom_LDOS.append(ldos_value)
   # print(atom_LDOS)
    LDOS_lists.append(atom_LDOS)
for i in range(N):
    calka = simps(LDOS_lists[i], energies)
    print("Calka pod wykresem",i+1,"=" ,calka)

for i,ldos_lists in enumerate(LDOS_lists):
    plt.plot(energies, ldos_lists, label="Atom {}".format(i+1))
print(ldos_lists[10])
plt.legend(labels=["Atom {}".format(i+1) for i in range(N)])
plt.xlabel('Energia')
plt.ylabel('LDOS')
plt.show()

LDOS_charges=[]

ed_to_zero_included=int((-Ed)/h)+1
for i  in range(len(LDOS_lists)):
    LDOS_charge= simps(LDOS_lists[i][0:ed_to_zero_included],energies[0:ed_to_zero_included])
    print("calka ladunku",i,LDOS_charge)
    LDOS_charges.append(LDOS_charge)

N_value=np.arange(0,N,1)
plt.xticks(np.arange(0, N, step=1))
plt.plot(N_value,LDOS_charges,'o-')
plt.xlabel('n')
plt.ylabel('Ładunek')
plt.show()

