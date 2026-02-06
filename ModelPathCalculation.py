#from larch.io import read_ascii
#from larch.xafs import pre_edge
from larch.xafs import feff6l
#import numpy as np
#from scipy import optimize
import os
import sys

directoryName="Path_WorkingDirectory"

ifExistDirectory = os.path.exists("./"+directoryName)
if not(ifExistDirectory):
    print("Directory "+directoryName+" does not exist")
    os.mkdir("./"+directoryName)
    print("Directory "+directoryName+" has been created")
    print("Please move the feff.inp file in the directory to calculate the paths")
    sys.exit()
  
files=os.listdir("./"+directoryName)
if len(files)==0:
    print(directoryName+" is empty")
    print("Please move the feff.inp file in the directory to calculate the paths")
    sys.exit()

#ifExistFile = os.path.exists("./enutFiles.txt")
#if ifExistFile == True:
#    os.remove("./enutFiles.txt")
    
feff6l(folder='./'+directoryName, feffinp='feff.inp',verbose=True)

