from larch.io import read_ascii
from larch.fitting import param, guess, param_group
from larch.xafs import pre_edge, autobk, feffpath, feffit_transform, feffit_dataset, feffit, feffit_report
from larch.wxlib.xafsplots import plot_chifit
import numpy as np
from scipy import optimize
import os
import sys
#from pprint import pprint

def SaveToFile(var,uncer,ExpName):
    ifExistFile = os.path.exists("./BondleghtFiles.txt")
    if ifExistFile == False:
        with open("./BondleghtFiles.txt","w") as txt_file:
            txt_file.write("#Ni-O"+"\t"+"Ni-O_uncer"+"\t"+"SigmaNi-O"+"\t"+"SigmaNi-O_uncer"+"\t"+"Ni-Ni"+"\t"+"Ni-Ni_uncer"+"\t"+"SigmaNi-Ni"+"\t"+"SigmaNi-Ni_uncer"+"\t"+"SpectrumName\n")
            txt_file.write("".join(str(var[0]))+"\t"+"".join(str(uncer[0]))+"\t"+"".join(str(var[1]))+"\t"+"".join(str(uncer[1]))+"\t"+"".join(str(var[2]))+"\t"+"".join(str(uncer[2]))+"\t"+"".join(str(var[3]))+"\t"+"".join(str(uncer[3]))+"\t"+"".join(ExpName[0:-8])+"\n")
        return
    with open("./BondleghtFiles.txt","a") as txt_file:
        txt_file.write("".join(str(var[0]))+"\t"+"".join(str(uncer[0]))+"\t"+"".join(str(var[1]))+"\t"+"".join(str(uncer[1]))+"\t"+"".join(str(var[2]))+"\t"+"".join(str(uncer[2]))+"\t"+"".join(str(var[3]))+"\t"+"".join(str(uncer[3]))+"\t"+"".join(ExpName[0:-8])+"\n")

def write_report(filename, out):
    "write report to file"
    try:
        f = open(filename[:-8]+'_report.txt', 'w')
        f.write(out)
        f.close()
    except:
        print( 'could not write %s' % filename)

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

def UpdateParForNextFitting(StringResults):
    lines=StringResults.split('\n')
    posVar = 0
    valuesPar=[]
    for line in lines:
        if line == '[[Variables]]':
            posVar = lines.index('[[Variables]]')
    for i in range(posVar+1,posVar+12):
        x=lines[i].split(' ')
        x = [i for i in x if i != '']
        valuesPar.append(float(x[2]))
    return  valuesPar[3], valuesPar[4], valuesPar[6], valuesPar[0], valuesPar[8], valuesPar[5], valuesPar[7],valuesPar[1], valuesPar[9], valuesPar[2], valuesPar[10]

def LookingBondlenght(StringResults):
    lines=StringResults.split('\n')
    posFeff1 = 0
    posFeff2 = 0
    valuesPar =[]
    ValuesUnce =[]
    for line in lines:
        if line == '     reff   =  1.95280000':
            posFeff1 = lines.index('     reff   =  1.95280000')
        if line == '     reff   =  2.85730000':
            posFeff2 = lines.index('     reff   =  2.85730000')
    for j in (posFeff1,posFeff2):
        x=lines[j+4].split(' ')
        x = [i for i in x if i != '']
        valuesPar.append(float(x[2]))
        ValuesUnce.append(float(x[4]))
        x=lines[j+6].split(' ')
        x = [i for i in x if i != '']
        valuesPar.append(float(x[2]))
        ValuesUnce.append(float(x[4]))    
    return  valuesPar, ValuesUnce 

def Fitting(NameFile):
    # read data
    EXAFS_data  = read_ascii('./'+directoryName+'/'+NameFile, labels='energy mu')
    pre_edge(EXAFS_data, group=EXAFS_data)
    Enut = e0calculation(EXAFS_data)
    EXAFS_data.e0 = Enut
    autobk(EXAFS_data.energy, EXAFS_data.mu, group=EXAFS_data, rbkg=1.0, kw=3)

    # define dataset to include data, pathlist, transform
    dset = feffit_dataset(data=EXAFS_data, pathlist=[path1,path2,path3,path4,path5,path6,path7,path8,path9,path10], transform=trans)

    # perform fit!
    out = feffit(pars, dset)
    report = feffit_report(out)

    #Consistency
    write_report(directoryName+'/'+NameFile, report)
    plot_chifit(dset)

#########Programs starts here#################

directoryName = "Fitting_WorkingDirectory"

ifExistDirectory = os.path.exists("./"+directoryName)
if not(ifExistDirectory):
    print("Directory "+directoryName+" does not exist")
    os.mkdir("./"+directoryName)
    print("Directory "+directoryName+" has been created")
    print("Please move the xmu or nor files for EXAFSfitting in this directory")
    sys.exit()
  
files=os.listdir("./"+directoryName)
if len(files)==0:
    print(directoryName+" is empty")
    print("Please move the xmu or nor files for EXAFSfitting in this directory")
    sys.exit()

ifExistFile = os.path.exists("./BondleghtFiles.txt")
if ifExistFile == True:
    os.remove("./BondleghtFiles.txt")

# define fitting parameter group
pars = param_group(s0    = param(0.8, vary=True),
                   enot  = param(-0.8, vary=True),
                   N_l = param(2, vary=True),
                   N_s = param(4, vary=True),
                   rol   = param(0.01, vary=True),
                   ros   = param(0.01, vary=True),
                   s_ro   = param(0.002, vary=True), 
                   rNi1 = param(0.01, vary=True),
                   s_rNi1 = param(0.002, vary=True),
                   rNi2 = param(0.01, vary=True),
                   s_rNi2 = param(0.002, vary=True),
                   rNi3 = param(0.01, vary=True),
                   s_rNi3 = param(0.002, vary=True),
                   rNi4 = param(0.01, vary=True),
                   s_rNi4 = param(0.002, vary=True))

# define a Feff Path, give expressions for Path Parameters
path1 = feffpath('./Path_WorkingDirectory/Long/feff0001.dat', degen = 1, s02 = 's0*N_l', e0 = 'enot', sigma2 = 's_ro',deltar = 'rol')
path2 = feffpath('./Path_WorkingDirectory/short/feff0001.dat', degen = 1, s02 = 's0*N_s', e0 = 'enot', sigma2 = 's_ro',deltar = 'ros')
path3 = feffpath('./Path_WorkingDirectory/ref/feff0002.dat', s02 = 's0', e0 = 'enot', sigma2 = 's_rNi1',deltar = 'rNi1')
path4 = feffpath('./Path_WorkingDirectory/ref/feff0004.dat', s02 = 's0', e0 = 'enot', sigma2 = '2*s_ro',deltar = '(ros+rol)/2')
path5 = feffpath('./Path_WorkingDirectory/ref/feff0005.dat', s02 = 's0', e0 = 'enot', sigma2 = '2*s_ro',deltar = '(ros+rol)/2')
path6 = feffpath('./Path_WorkingDirectory/ref/feff0006.dat', s02 = 's0', e0 = 'enot', sigma2 = 's_rNi1+s_ro',deltar = '((N_s*ros+N_l*rol)/(N_s+N_l)+rNi1)/2')
path7 = feffpath('./Path_WorkingDirectory/ref/feff0052.dat', s02 = 's0', e0 = 'enot', sigma2 = 's_rNi2',deltar = 'rNi2')
path8 = feffpath('./Path_WorkingDirectory/ref/feff0055.dat', s02 = 's0', e0 = 'enot', sigma2 = 's_rNi3',deltar = 'rNi3')
path9 = feffpath('./Path_WorkingDirectory/ref/feff0115.dat', s02 = 's0', e0 = 'enot', sigma2 = 's_rNi1+s_rNi4',deltar = '(rNi1+rNi4)/2')
path10 = feffpath('./Path_WorkingDirectory/ref/feff0115.dat', s02 = 's0', e0 = 'enot', sigma2 = 's_rNi4',deltar = 'rNi4')

# set tranform / fit ranges
trans = feffit_transform(kmin=2.57, kmax=13.6, kw=3, dk=0.5, window='hanning', rmin=1.0, rmax=5.8, dr=0.5)

for x in files:
    if x[-3:]!='xmu' and x[-3:]!='nor':
        next
    else:
        Fitting(x)
