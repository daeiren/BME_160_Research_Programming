#> 1) Isolate chromosome 4 of drosophila
import sys
def doOpen(inFile = ''):
  if inFile == '':
    return open(sys.stdin)
  else:
    return open(inFile)
  
def isolateChromasome(chromosome = '4', inFile = "simulans_multisamp_all_chr.vcf"):
  with doOpen(inFile) as file:
    for line in file:
      if line.startswith(chromosome):
        print(line.strip())

# This short program allowed us to (with a lot of time) cut down a 32 Gb vcf file of over 8 million lines to on of ~0.1 Gb and 30k lines.
# Now, with clean.txt, we have isolated chromosome 4. Chromosome 4 is the shortest chromosome in drosophila simulans, allowing us to test our code without running into too much hardware restraints. Simply opening the file in a text editor was extremely long
# As a part of our research, we found other tools that bioinformatics professionals use in the field such as BCFtools or in the command line, grep. Unfortunately, the hardware we had access to also did not run fast enough nor had the space to support a 32 Gb file
# the 
#> 2) Store the information into a dictionary for later use
import numpy as np
import matplotlib.pyplot as plt


def VCFParser(inFile = "clean.txt", qualityFilter = 10):
  with open(inFile,'r') as file:
    data = []
    for line in file:
      if line == "":
        break
      # VCF files are tab delimited, meaning it is a text file with its columns separated by tabs. Other ways files may be stored are comma delimited or others.
      # In this case, the columns of interest are the position, reference, and alt
      infoField = line.split("\t")
      if infoField[5] > qualityFilter:
        data.append([int(infoField[1]), infoField[3], [j for j in infoField[4].split(",")]])
  return np.array(data)

def filterIndels(inData):
  data = []
  for variant in inData:
    if (len(variant[1]) != 1) and (max([len(alt) for alt in variant[2]]) != 1):
      data.append(variant)
  return np.array(data)

def binSort(inData, binSize = 1024):
  binCount = int(inData[0][-1] // binSize) + 1
  bins =  np.zeros((binCount,), dtype=int)

  for variant in inData:
    bins[variant[0] // binSize] += 1

  return bins

def plotAll(inData):
  x = np.linspace(0,len(inData))
  y = inData

  plt.










