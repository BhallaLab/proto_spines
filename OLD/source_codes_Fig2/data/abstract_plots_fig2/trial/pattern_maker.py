
import moose
import numpy as np
import rdesigneur as rd
import matplotlib.pyplot as plt
import os.path
import xml.etree.ElementTree as ET
import math
import sys
import argparse
import pandas as pd
parser = argparse.ArgumentParser()
parser.add_argument('--s', type = str, required  = True)
parser.add_argument('--model', type = str, required  = True)
parser.add_argument('--position', type = float, required  = True)
parser.add_argument('--numStim', type = int, required  = True)
parser.add_argument('--vary_stim', type = int, required  = True)
parser.add_argument('--time', type = float, required  = True)

args = parser.parse_args()

Source = float(args.s)
model = str(args.model)
distS = 0.1e-6
timePer = 1e-3

params={
        #'diffusionL':1,
        'diffusionL':1e-07,
        #'diffA':1000,
       'diffA':0, 
       #'diffB':0,
       'diffB':0,
        #'dendDia':10,
        #'dendL':100,
       #'dendL':100e-06,
       }
       
numDendSegments=120
comptLenBuff=1e-06
comptLen=1e-06
#comptDia=1e-06
RM=1.0
RA=10.0
CM=0.001
def computeTP(posPer):
    print('in computeTP')
    a = moose.element( '/model/chem/dend/A' )
    rec = moose.element( '/model/chem/dend/rec' )
    w = len(a.vec.n)
    h = w
    v2d = [[0 for x in range(w)] for y in range(h)]
    anC = []
    mm=moose.vec('/model/chem/dend/mesh')
    diffL = moose.element('/model/chem/dend').diffLength
    print(a.vec[0].nInit, 'diff length', diffL)
    extraDiff = 1e-11
    stim_list = []
    for i in range(len(a.vec.n)):
      stim_list.append( diffL**2*(Source/(4*np.pi*timePer*extraDiff))*np.exp(- (posPer * diffL - mm[i].Coordinates[0])**2 /(4*extraDiff*timePer))*np.exp(-(distS**2)/(4*extraDiff*timePer)) )
    return stim_list


def writeXML(storeAvec,trialNum,fileName):
    if os.path.isfile(fileName):
       tree = ET.parse(fileName)
       root = tree.getroot()
       for i in range(len(storeAvec)):
          avec = ET.SubElement(root, 'avec'+str(i)+trialNum)
          avec.text = ''.join(str(j)+' ' for j in storeAvec[i])+'\n'
       #times = ET.SubElement(root, 'times')
       #times.text = ''.join(str(j)+' ' for j in timeArr)+'\n'
       #xmaxFWHH = ET.SubElement(root, 'xmaxFWHH'+trialNum)
       #xmaxFWHH.text = ''.join(str(k)+' ' for k in maxFWHH)+'\n'
       #tree = ET.ElementTree(root)
       tree.write(fileName) 
    else:
       root = ET.Element('Data')
       for i in range(len(storeAvec)):
          avec = ET.SubElement(root, 'avec'+str(i)+trialNum)
          avec.text = ''.join(str(j)+' ' for j in storeAvec[i])+'\n'
       #times = ET.SubElement(root, 'times')
       #times.text = ''.join(str(j)+' ' for j in timeArr)+'\n'
       #xmaxFWHH = ET.SubElement(root, 'xmaxFWHH'+trialNum)
       #xmaxFWHH.text = ''.join(str(k)+' ' for k in maxFWHH)+'\n'
       tree = ET.ElementTree(root)
       tree.write(fileName)

def makeDendProto():
    dend=moose.Neuron('/library/dend')
    prev=rd.buildCompt(dend,'soma',RM=RM,RA=RA,CM=CM,dia=1e-06,x=0,dx=comptLenBuff)
    x=comptLenBuff
    y=0.0
    comptDia=1e-06

    for i in range(numDendSegments):
      dx=comptLen
      dy=0
      #comptDia +=1.7e-08
      compt=rd.buildCompt(dend,'dend'+str(i),RM=RM,RA=RA,CM=CM,x=x,y=y,dx=dx,dy=dy,dia=comptDia)
      moose.connect(prev,'axial',compt,'raxial')
      prev=compt
      x+=dx
      y+=dy
      
    compt=rd.buildCompt(dend,'dendL',RM=RM,RA=RA,CM=CM,x=x,y=y,dx=comptLenBuff,dy=dy,dia=comptDia)
    moose.connect(prev,'axial',compt,'raxial')

    return dend


def makeChemProto(name='hydra'):
        chem=moose.Neutral('/library/'+name)
        compt=moose.CubeMesh('/library/'+name + '/' + name)
        A=moose.Pool(compt.path+'/A')
        B=moose.Pool(compt.path+'/B')
        rec = moose.Pool(compt.path+'/rec')
        
        #A.diffConst=params['diffA']
        #B.diffConst=params['diffB']
        Adot = moose.Function( A.path + '/Adot' )
        Bdot = moose.Function( B.path + '/Bdot' )
        if model == "wave":
          Adot.expr="-x0+(x0^2/(0.8+0.01*x0^2))*x1+(t>0)*(t<2)*x2"
          Bdot.expr="x0-(x0^2/(0.8+0.01*x0^2))*x1+0*x2"
        if model == "Turing":  
          alpha = 0.01
          beta = 0.1
          kaux = 0.1
          k1aux = 0.01
          #Adot.expr="0 * x0 + " + str(kaux)+"*x0^2*x1 - (" + str(alpha) + "+ " + str(beta) + ") * x0 + " + str(k1aux)+"*x1+(t>0)*(t<2) * x2"
          #Bdot.expr="0 * x0 + " + str(-kaux)+"*x0^2*x1+ " + str(beta) + " * x0 - "+str(k1aux)+ "*x1+0.01+0.0*x2"
          Adot.expr="0 * x0 + " + str(kaux)+"*x0^2*x1 - (" + str(alpha) + "+ " + str(beta) + ") * x0 + " + str(k1aux)+"*x1 + (t>0)*(t<2) * x2"
          Bdot.expr="0 * x0 + " + str(-kaux)+"*x0^2*x1 + (" + str(0) + "+" + str(beta) + ") * x0 - " + str(k1aux)+ "*x1 + 0.01 + 0.0*x2"
        
 
        
        print(moose.showmsg(Adot))
        Adot.x.num = 3 #2
        Bdot.x.num = 3 #2
        moose.connect( A, 'nOut', Adot.x[0], 'input' )
        moose.connect( B, 'nOut', Adot.x[1], 'input' )
        moose.connect( rec, 'nOut', Adot.x[2], 'input' )
        moose.connect( Adot, 'valueOut', A, 'increment' )

        moose.connect( A, 'nOut', Bdot.x[0], 'input' )
        moose.connect( B, 'nOut', Bdot.x[1], 'input' )
        moose.connect( rec, 'nOut', Bdot.x[2], 'input' )
        moose.connect( Bdot, 'valueOut', B, 'increment' )
        
def update(pos):
    #moose.delete('/model')
    library=moose.Neutral('/library')
    makeDendProto()
    makeChemProto()
    rdes=rd.rdesigneur(
        turnOffElec=True,
        chemPlotDt = 0.1, 
        diffusionLength=params['diffusionL'],
        #cellProto=[['cell','soma']],
        cellProto=[['elec','dend']],
        chemProto=[['hydra','hydra']],
        chemDistrib=[['hydra', '#soma#,#dend#', 'install', '1']],
        plotList=[
            ['soma', '1', 'dend/A', 'n', '# of A'],
            ['soma', '1', 'dend/B', 'n', '# of B'],
        ],
    #    moogList = [['soma', '1', 'dend/A', 'n', 'num of A (number)']]
        )
    moose.le( '/library' )
    moose.le( '/library/hydra' )
    #moose.showfield( '/library/soma/soma' )
    rdes.buildModel()
    #moose.element('/model/chem/dend/B').vec[50].nInit=15.5
    
    A = moose.element('/model/chem/dend/A')
    B = moose.element('/model/chem/dend/B')
    rec = moose.element('/model/chem/dend/rec')
    
    A.diffConst=1e-13  #1e-14
    B.diffConst=1e-11  #1e-12
    rec.diffConst=0  #1e-12
    avec = moose.vec('/model/chem/dend/A').n
    savec = avec.size
    moose.reinit()
    moose.element('/model/chem/dend/A').vec.conc=0.0
    moose.element('/model/chem/dend/B').vec.conc=0.0
    #moose.element('/model/chem/dend/A').vec[400].conc=0.8/1000
    #moose.element('/model/chem/dend/B').vec[400].conc=0.8/1000
    #moose.element('/model/chem/dend/A').vec[800].conc=0.8/1000
    #moose.element('/model/chem/dend/B').vec[800].conc=0.8/1000
    stim_spacing = 20e-6
    rvec = [0] * len(avec)
    for n in range(args.numStim):
       if n == 0:
           rvec = np.asarray(rvec) + args.vary_stim * np.asarray( computeTP( (args.position + n * stim_spacing) / params["diffusionL"]) )
       else:
           rvec = np.asarray(rvec) + np.asarray( computeTP( (args.position + n * stim_spacing) / params["diffusionL"]) )
    moose.vec('/model/chem/dend/rec').conc = np.asarray(rvec) / 1000
   # for i in range(1,60):
    print(moose.vec('/model/chem/dend/rec').conc)
    moose.start(args.time)
    avec = moose.vec( '/model/chem/dend/A' ).n
    bvec = moose.vec( '/model/chem/dend/B' ).n
    x = np.linspace(0, numDendSegments * comptLen, len(avec))
    df = pd.DataFrame()
    df["x"] = x
    df["A"] = avec
    df["B"] = bvec
    df.to_csv("./" + args.model + "_" + args.s + "_" + str(args.position) + "_" + str(args.numStim) + "_" + str(args.vary_stim) + "_" + str(args.time) +  ".csv")
    

update(args.position)
 

                   
