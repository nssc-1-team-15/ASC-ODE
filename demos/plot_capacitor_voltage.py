import numpy as np
import matplotlib.pyplot as plt
import os
import sys

inputfiles = sys.argv[1:]

# names to be given relative to the demos folder

if not inputfiles:
    print("Usage: python plot_capacitor_voltage.py <input_file1> <input_file2> ...")
    sys.exit(1)

for inputfile in inputfiles:
    data = np.loadtxt(inputfile, usecols=(0, 1, 2))

    plt.plot(data[:, 0], data[:, 1], label='Capacitor voltage')
    #plt.plot(data[:, 0], data[:, 2], label='Time variable')

    plt.xlabel('Time [s]')
    #plt.ylabel('Voltage [V] / Time [s]')
    plt.ylabel('Voltage [V]')
    plt.title('Capacitor Voltage Time Evolution')
    plt.legend()
    plt.grid()

    outputfile = os.path.splitext(inputfile)[0] + '.png'
    plt.savefig(outputfile, dpi=150, bbox_inches='tight')
    plt.close()

    print(f"Saved {outputfile}")