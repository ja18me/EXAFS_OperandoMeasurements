from larch.io import read_ascii
from larch.xafs import pre_edge
import numpy as np
from scipy import optimize

directoryName="WorkingDirectory"


def SaveToFile(Energy,ExpName):
    ifExistFile = os.path.exists("./enutFiles.txt")
    if ifExistFile == False:
        with open("./enutFiles.txt","w") as txt_file:
            txt_file.write("Enut"+"\t"+"SpectrumName\n")
            txt_file.write("".join(str(Energy))+"\t"+"".join(ExpName[0:-4])+"\n")
        return
    with open("./enutFiles.txt","a") as txt_file:
        txt_file.write("".join(str(Energy))+"\t"+"".join(ExpName[0:-4])+"\n")

def e0calculation(DataSet):
    ene = np.zeros(shape=(1))
    fla = np.zeros(shape=(1))
    for i in range(DataSet.flat.size):
        if DataSet.flat[i]>0.42 and DataSet.flat[i]<0.58 :
            e1=np.array([DataSet.energy[i]])
            f1=np.array([DataSet.flat[i]])
            ene = np.concatenate((ene, e1))
            fla = np.concatenate((fla, f1))
    ene=np.delete(ene,0)
    fla=np.delete(fla,0)

    def func(x,a,b):
        return a*x+b

    var, cov = optimize.curve_fit(func, xdata = ene, ydata = fla)
    
    return (0.5-var[1])/var[0]
    

import os
import sys
ifExistDirectory = os.path.exists("./"+directoryName)
if not(ifExistDirectory):
    print("Directory "+directoryName+" does not exist")
    os.mkdir("./"+directoryName)
    print("Directory "+directoryName+" has been created")
    print("Please move the files for e0 calculation in this directory")
    sys.exit()
  
files=os.listdir("./"+directoryName)
if len(files)==0:
    print(directoryName+" is empty")
    print("Please move the files for e0 calculation in this directory")
    sys.exit()

ifExistFile = os.path.exists("./enutFiles.txt")
if ifExistFile == True:
    os.remove("./enutFiles.txt")
    
for x in files:
    if x[-3:]!='xmu':
        next
    else:
        dat = read_ascii("./"+directoryName+"/"+x, labels='energy mu i0')
        pre_edge(dat, group=dat)
        Enut = e0calculation(dat)
        SaveToFile(Enut,x)
