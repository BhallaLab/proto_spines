import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import sys
import argparse
parser = argparse.ArgumentParser()
parser.add_argument('--s', type = str, required  = True)
parser.add_argument('--model', type = str, required  = True)
parser.add_argument('--position', type = float, required  = True)
parser.add_argument('--numStim', type = int, required  = True)
parser.add_argument('--vary_stim', type = int, required  = True)
parser.add_argument('--time', type = float, required  = True)

args = parser.parse_args()

if args.model == "wave":
    file = pd.read_csv("./" + args.model + "_" + args.s + "_" + str(args.position) + "_" + str(args.numStim) + "_" + str(args.vary_stim) + ".csv")
else:
    file = pd.read_csv("./" + args.model + "_" + args.s + "_" + str(args.position) + "_" + str(args.numStim) + "_" + str(args.vary_stim) + "_" + str(args.time) + ".csv")

plt.plot(np.asarray(file["x"]) * 1e6, file["A"])
print("SUM: ", sum(file["A"]) + sum(file["B"]))
plt.show()
