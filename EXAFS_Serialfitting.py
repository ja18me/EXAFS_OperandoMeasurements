from larch.io import read_ascii
from larch.fitting import param, guess, param_group
from larch.xafs import pre_edge, autobk, feffpath, feffit_transform, feffit_dataset, feffit, feffit_report
from larch.wxlib.xafsplots import plot_chifit
import numpy as np
from scipy import optimize
import os
import sys
#from pprint import pprint

def SaveToFile(var_dictionary,ExpName):
    for key in var_dictionary:
        ifExistFile_Var = os.path.exists("./"+key+"_SeqFitting.txt")
        if ifExistFile_Var == False:
            Labels="#SpectrumName"
            Values="".join(ExpName[0:-8])
            for n in var_dictionary[key]:
                Labels+="\t"+"".join(n)
                Values+="\t"+"".join(str(var_dictionary[key][n]))
            with open("./"+key+"_SeqFitting.txt","w") as txt_file:
                txt_file.write(Labels+"\n")
                txt_file.write(Values+"\n")
            print(key+"_data saved in File: "+key+"_SeqFitting.txt")
            continue
        Values="".join(ExpName[0:-8])
        for n in var_dictionary[key]:
            Values+="\t"+"".join(str(var_dictionary[key][n]))
        with open("./"+key+"_SeqFitting.txt","a") as txt_file:
            txt_file.write(Values+"\n")
            
def write_report(filename, out):
    #write report to file
    try:
        f = open(filename[:-8]+'_report.txt', 'w')
        f.write(out)
        f.close()
    except:
        print( 'could not write %s' % filename)

def write_Exp_Model_Data(filename, dataset):
    try:
        f = open(filename[:-8]+'_expData.txt', 'w')
        f.write("k"+"\t"+"chi"+"\t"+"kwin"+"\t"+"r"+"\t"+"chir_mag"+"\t"+"chir_pha"+"\t"+"chir_re"+"\t"+"chir_im"+"\n")
        for i in range(len(dataset.data.k)):
            f.write(str(dataset.data.k[i])+"\t"+str(dataset.data.chi[i])+"\t"+str(dataset.data.kwin[i])+"\t"+str(dataset.data.r[i])+"\t"+str(dataset.data.chir_mag[i])+"\t"+str(dataset.data.chir_pha[i])+"\t"+str(dataset.data.chir_re[i])+"\t"+str(dataset.data.chir_im[i])+"\n")
        f.close()
    except:
        print( 'could not write %s' % filename)

    try:
        f = open(filename[:-8]+'_modelData.txt', 'w')
        f.write("k"+"\t"+"chi"+"\t"+"kwin"+"\t"+"r"+"\t"+"chir_mag"+"\t"+"chir_pha"+"\t"+"chir_re"+"\t"+"chir_im"+"\n")
        for i in range(len(dataset.model.k)):
            f.write(str(dataset.model.k[i])+"\t"+str(dataset.model.chi[i])+"\t"+str(dataset.model.kwin[i])+"\t"+str(dataset.model.r[i])+"\t"+str(dataset.model.chir_mag[i])+"\t"+str(dataset.model.chir_pha[i])+"\t"+str(dataset.model.chir_re[i])+"\t"+str(dataset.model.chir_im[i])+"\n")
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

def Consistency(StringResults):
    lines=StringResults.split('\n')
    DataSections=['[[Statistics]]','[[Variables]]']
    data_objects={} #Store dictionary with Statisctics and fitting results keys in that order
    for section in DataSections: 
        i_ini = [lines.index(j) for j in lines if j == section]
        for m in lines[i_ini[0]:]:
            if m == ' ':
              i_f = lines[i_ini[0]:].index(' ')+i_ini[0]
              break
        data_objects[section[2:5]]=RetrievingData(lines[i_ini[0]+1:i_f],section)
    return data_objects

def RetrievingData(List_string,secTitle):
    data_dic={}
    for content in List_string:
        cont = content.split(' ')
        cont = [j for j in cont if j !='']
        if cont[0]=='nvarys,':
            data_dic[cont[0][:-1]]=float(cont[-2][:-1])
            data_dic[cont[1]]=float(cont[-1])
            continue
        if secTitle == '[[Variables]]':
            data_dic[cont[0]]=float(cont[2])
            data_dic[cont[0]+'_var']=float(cont[4])
            continue
        data_dic[cont[0]]=float(cont[-1])            
    return data_dic

def Fitting(NameFile):
    # read data
    EXAFS_data  = read_ascii('./'+directoryName+'/'+NameFile, labels='energy mu')
    pre_edge(EXAFS_data, group=EXAFS_data)
    Enut = e0calculation(EXAFS_data)
    EXAFS_data.e0 = Enut
    autobk(EXAFS_data.energy, EXAFS_data.mu, group=EXAFS_data, e0=Enut, rbkg=1.0, kw=3)

    # define dataset to include data, pathlist, transform
    dset = feffit_dataset(data=EXAFS_data, pathlist=paths, transform=trans)

    # perform fit!
    out = feffit(pars, dset)
    report = feffit_report(out)
    report_data = Consistency(report)
    
    # Next fitting
    #var = report_data['Var'] #we get a dictionary element with the best fit numbers to feed into the next fitting
    #for key in var: #feeding the previous numbers into the new par for a sequential fitting.
    #    try:
    #        pars[key].value = var[key]
    #    except AttributeError:
    #        pass
    #parsvar=vars(pars)
    #pprint(parsvar)
 
    #Save Ni-O and Ni-Ni values & statistics
    SaveToFile(report_data, NameFile)
    
    #Consistency
    write_report(directoryName+'/'+NameFile, report)
    write_Exp_Model_Data(directoryName+'/'+NameFile, dset)
    #plot_chifit(dset)

#########Programs starts here#################

directoryName = "Fitting_WorkingDirectory"

ifExistDirectory = os.path.exists("./"+directoryName)
if not(ifExistDirectory):
    print("Directory "+directoryName+" does not exist")
    os.mkdir("./"+directoryName)
    print("Directory "+directoryName+" has been created")
    print("Please move the xmu or nor files for EXAFSfitting in this directory")
    sys.exit()
  
filesempty=os.listdir("./"+directoryName)
if len(filesempty)==0:
    print(directoryName+" is empty")
    print("Please move the xmu or nor files for EXAFSfitting in this directory")
    sys.exit()

OldTextFiles = os.listdir("./"+directoryName)
for item in OldTextFiles:
    if item.endswith(".txt"):
        os.remove("./"+directoryName+"/"+item)

ifExistFile = os.path.exists("./Sta_SeqFitting.txt")
if ifExistFile == True:
    os.remove("./Sta_SeqFitting.txt")

ifExistFile = os.path.exists("./Var_SeqFitting.txt")
if ifExistFile == True:
    os.remove("./Var_SeqFitting.txt")


#s0    = 0.91289944 from metal foil
#param(expr='1 - x_s - x_m')
# define fitting parameter group
pars = param_group(s0    = param(0.9, vary=True),
                   enot  = param(4.8, vary=True),
                   ro    = param(0.01, vary=True),
                   s_ro   = param(0.002, vary=True),
                   rNi1 = param(0.01, vary=True),
                   s_rNi1 = guess(0.002))
                   #rNi2 = param(0.01, vary=True),
                   #s_rNi2 = param(0.002, vary=True),
                   #rNi3 = param(0.01, vary=True),
                   #s_rNi3 = param(0.002, vary=True),
                   #rNi4 = param(0.01, vary=True),
                   #s_rNi4 = param(0.002, vary=True))

# define a Feff Path, give expressions for Path Parameters
paths=[]
paths.append(feffpath('./Path_WorkingDirectory/normal/feff0001.dat', degen = 6, s02 = 's0', e0 = 'enot', sigma2 = 's_ro',deltar = 'ro'))
paths.append(feffpath('./Path_WorkingDirectory/normal/feff0002.dat', degen = 6, s02 = 's0', e0 = 'enot', sigma2 = 's_rNi1',deltar = 'rNi1'))
#paths.append(feffpath('./Path_WorkingDirectory/long/feff0002.dat', degen = 12, s02 = 's0*x_l', e0 = 'enot', sigma2 = 's_rNi1',deltar = 'rNi1'))
#paths.append(feffpath('./Path_WorkingDirectory/ref/feff0006.dat', s02 = 's0', e0 = 'enot', sigma2 = 's_rNi1+2*s_ro',deltar = '((ros+rol)/2+rNi1)/2'))
#paths.append(feffpath('./Path_WorkingDirectory/ref/feff0052.dat', s02 = 's0', e0 = 'enot', sigma2 = 's_rNi2',deltar = 'rNi2'))
#paths.append(feffpath('./Path_WorkingDirectory/ref/feff0055.dat', s02 = 's0', e0 = 'enot', sigma2 = 's_rNi3',deltar = 'rNi3'))
#paths.append(feffpath('./Path_WorkingDirectory/ref/feff0115.dat', s02 = 's0', e0 = 'enot', sigma2 = 's_rNi1+s_rNi4',deltar = '(rNi1+rNi4)/2'))
#paths.append(feffpath('./Path_WorkingDirectory/ref/feff0115.dat', s02 = 's0', e0 = 'enot', sigma2 = 's_rNi4',deltar = 'rNi4'))

# set tranform / fit ranges
trans = feffit_transform(kmin=2.7, kmax=10.9, kweight=3, dk=1.0, window='hanning', rmin=1.0, rmax=3.2, dr=0.5)

files=os.listdir("./"+directoryName)
for x in files:
    if x[-3:]!='xmu' and x[-3:]!='nor':
        next
    else:
        Fitting(x)
        print("File name: {0} done. {1:3d} of {2:3d}".format(x[:-8],files.index(x)+1,len(files)))
