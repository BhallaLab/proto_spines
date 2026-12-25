import os
import sys
sys.stdout = open(os.devnull, "w")
import tag
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sys
import xml.etree.ElementTree as ET
from matplotlib import animation
import math
import totalEnergy as TE
import readXML
import pandas as pd
import matplotlib
matplotlib.rcParams.update({'font.size': 14})


fig = plt.figure(figsize = (8,6))
ax1 = plt.axes( xlim = (0, TE.Length), ylim = (0, 0.15) )
ax2 = ax1.twinx()

#ax1.set_xlim([3.5, 6.5])
ax1.set_ylim([0, 0.25])

ax2.set_ylim([0, 5.0])

ax1.set_xlabel(r"$\mu m$")
#ax1.set_ylabel("Height $\mu m$")
ax1.text(-0.1, 0.5, r'Shape height $\mu m$ ', color='blue', size=18,
        ha='right', va='center', rotation=90, transform=ax1.transAxes)

ax2.text(1.1, 0.7, r'Calcium ($\mu M$)', color='red', size=18,
        ha='right', va='center', rotation=90, transform=ax2.transAxes)
ax2.text(1.1, 0.25, 'IRSp53_act ', color='green', size=18,
        ha='right', va='center', rotation=90, transform=ax2.transAxes)

#ax2.set_ylabel("IRsp53_act \n Calcium $\mu M$")


line1, = ax1.plot([], [], lw=2)
line2, = ax2.plot([], [], lw=2)
line3, = ax2.plot([], [], lw=2)
line4, = ax2.plot([], [], lw=2)
line5, = ax2.plot([], [], lw=2, marker = "o", markersize = 18, mfc = "b", mec = "b")
line6, = ax2.plot([], [], lw=2, marker = "o", markersize = 18, mfc = "orange", mec = "orange")
line1.set_color('blue')
line2.set_color('red')
line3.set_color('green')
line4.set_color('magenta')
line5.set_color('b')
line6.set_color('orange')
line_in, = ax1.plot([], [], lw=2)
line_in.set_color('magenta')
texts_in=ax1.text(.2,.8, "{}".format(0.1), transform=ax1.transAxes, color = 'k')
texts=ax1.text(.4,.95, "{}".format(0.1), transform=ax1.transAxes, color = 'b')
texts_m=ax2.text(.6,.8, "{}".format(0.1), transform=ax1.transAxes, color = 'g')
texts_c=ax2.text(.8,.9, "{}".format(0.1), transform=ax1.transAxes, color = 'r')
#texts_mem=ax2.text(.2,.6, "{}".format(0.1), transform=ax1.transAxes, color = 'magenta')

def init():
    line1.set_data([], [])
    line2.set_data([], [])
    line3.set_data([], [])
    line4.set_data([], [])
    line5.set_data([], [])
    line6.set_data([], [])
    line_in.set_data([], [])
    return line1, line_in, line2, line3, line5, line6
   


def animate(i):
    i = shift + i
    time = chemTimes[i]
    if len(shapeTimes) > 0:
      if time > shapeTimes[0]:
          x = np.asarray(an_yX[0])
          y = np.asarray(an_yY[0])
          line1.set_data(x, y)
          an_yX.pop(0)
          an_yY.pop(0)
          shapeTimes.pop(0)
    else:  
      line1.set_data([0], [0])
    c = np.asarray(an_yC[i])
    cyt = np.asarray(an_yCyt[i])
    mem = np.asarray(an_yMem[i])
    c = 1e3 * c / (TE.Na * TE.V_voxel)
    cyt = 1e3 * cyt / (TE.Na * TE.V_voxel)
    #mem = 1e3 * mem / (TE.Na * TE.V_voxel)
    texts_in.set_text('t = '+ str(round(time,1)))
    texts.set_text('Evolving shape')
    #texts_in.set_text('Initial')
    texts_c.set_text('Calcium')
    texts_m.set_text('IRSp53_act')
    #texts_mem.set_text('Dome location')
    line2.set_data(x_vec, c)
    line3.set_data(x_vec, cyt)
    #line4.set_data(x_vec, mem)
    line5.set_data([], [])
    line6.set_data([], [])
    if len(stimTime) > 0:
        if time >= (stimTime[0] - 0.25):
            line5.set_data([stimLoc[0] * 1e6], [3])
            stimTime.pop(0)
            stimLoc.pop(0)
    if len(bgTime) > 0:
        if time >= (bgTime[0] - 0.25):
            line6.set_data([bgLoc[0] * 1e6], [3])
            bgTime.pop(0)
            bgLoc.pop(0)
    plt.tight_layout()
    
    #line_in.set_data(an_yX[0],an_yY[0])
    return line1,line_in, line2, line3, line4, line5

directory = "./"
tag_string = tag.tag_string



xmlfilename1 = tag_string+"X.xml"
xmlfilename2 = tag_string+"Y.xml"
xmlfilename3 = tag_string+"Ca.xml"
xmlfilename4 = tag_string+"cytosol.xml"
#xmlfilename5 = tag_string+"membrane.xml"
xmlfilename5 = tag_string+"marker.xml"

shapeTimes = list(pd.read_csv(tag_string + "shapeTimes.csv")["0"])
chemTimes = list(pd.read_csv(tag_string + "chemTimes.csv")["time"])

xmlfiles = [xmlfilename1,xmlfilename2, xmlfilename3, xmlfilename4, xmlfilename5]
for root, dirs, files in os.walk(directory):
    for xmlfile in range(len(xmlfiles)): 
        for file in files:  
            if file == xmlfiles[xmlfile]:
               print("File under processing: ", xmlfiles[xmlfile]) 
               tree1 = ET.parse(directory + "/" + xmlfiles[xmlfile])
               tree = [tree1]
               if xmlfiles[xmlfile] == xmlfilename1:
                 sum_anX,max_an_yX,an_yX=readXML.plotXML(xmlfiles[xmlfile],tree)
                 print(len(an_yX))
               if xmlfiles[xmlfile] == xmlfilename2:
                 sum_anY,max_an_yY,an_yY=readXML.plotXML(xmlfiles[xmlfile],tree)
                 print(len(an_yY))
               if xmlfiles[xmlfile] == xmlfilename3:
                 sum_anC,max_an_yC,an_yC=readXML.plotXML(xmlfiles[xmlfile],tree)
                 print(len(an_yC))
                 num_voxels = len(an_yC[-1])
                 print("Length: ", TE.Length)
                 x_vec = np.linspace(0, TE.Length, num_voxels)
               if xmlfiles[xmlfile] == xmlfilename4:
                 sum_anCyt,max_an_yCyt,an_yCyt=readXML.plotXML(xmlfiles[xmlfile],tree)
                 print(len(an_yCyt))
               if xmlfiles[xmlfile] == xmlfilename5:
                 sum_anMem,max_an_yMem,an_yMem=readXML.plotXML(xmlfiles[xmlfile],tree)

if "an_yX" not in globals() or "an_yY" not in globals():
   sys.exit("Missing " + xmlfilename1 + " / " + xmlfilename2 + ": run data_extract.py with the same arguments first")

stim_C = pd.read_csv(tag_string + "stim.csv")
stimTime = list(stim_C["timeC"])
stimLoc = list(stim_C["locC"])
stim_NC = pd.read_csv(tag_string + "bg.csv")
bgTime = list(stim_NC["timeIC"])
bgLoc = list(stim_NC["locIC"])
directory = "./animations/"
if not os.path.isdir(directory):
   os.makedirs(directory, exist_ok=True)
start_frame = 0
start_rate = 4
num_splits = 6
num_frames = len(an_yC)
equal_parts = int(num_frames / num_splits)
print("Len of parts: ", equal_parts)
rate_shift = 2
shift = 0
part_file = os.path.join(directory, tag_string + "_combine")
open(part_file, "w").close()
for part in range(num_splits):
   full_path = os.path.join(directory, tag_string + "_part_" + str(part) + ".mp4")
   with open(part_file, "a", encoding="utf-8") as f:
       f.write("file " + tag_string + "_part_" + str(part) + ".mp4\n")
   part_frames = equal_parts if part < num_splits - 1 else num_frames - shift
   anim = animation.FuncAnimation(fig, animate, init_func=init, frames=part_frames, interval=5, blit=True)
   anim.save(full_path, fps=start_rate, extra_args=['-vcodec', 'libx264'])
   start_rate = start_rate + rate_shift
   shift = shift + part_frames

combined_path = os.path.join(directory, tag_string + ".mp4")
part_inputs = "".join(" -i " + os.path.join(directory, tag_string + "_part_" + str(part) + ".mp4") for part in range(num_splits))
os.system("ffmpeg -y -v error" + part_inputs + " -filter_complex concat=n=" + str(num_splits) + ":v=1:a=0 -fps_mode vfr -c:v libx264 -pix_fmt yuv420p " + combined_path)


