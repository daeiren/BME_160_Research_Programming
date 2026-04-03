from sequenceAnalysis import NucParams, ProteinParam, FastAreader
import sys
print(sys.argv)
def main (fileName1=None,fileName2=None):
    myReader1 = FastAreader(sys.argv[1])
    myReader2 = FastAreader(sys.argv[2])
    myNuc1 = NucParams()
    myNuc2 = NucParams()
    
    for head, seq in myReader1.readFasta() :
        myNuc1.addSequence(seq)

    for head, seq in myReader2.readFasta():
        myNuc2.addSequence(seq)

    try:
        assert myNuc1.dnaRaiseFlag == myNuc2.dnaRaiseFlag
    except:
        raise Exception("Cannot compare DNA and RNA")
    
    print('GC content comparison\nseq1\tseq2\n{:.1f}\t{:.1f}'.format((myNuc1.nucComp["G"] + myNuc1.nucComp["C"] / myNuc1.nucCount()), (myNuc2.nucComp["G"] + myNuc2.nucComp["C"] / myNuc2.nucCount() )))
    
    if myNuc1.dnaRaiseFlag:
        nucs = {k: value for k, value in sorted(myNuc1.dnaCodonTable.items(), key=lambda item: item[1])}
    else:
        nucs = {k: value for k, value in sorted(myNuc1.rnaCodonTable.items(), key=lambda item: item[1])}

    print('Amino acid composition comparison')

    for nucI in nucs:
        if myNuc1.codonComp[nucI] or myNuc2.codonComp[nucI]:        
            nuc = nucI
            aa = nucs.get(nucI)

            if myNuc1.dnaRaiseFlag:
                try:
                    val1 = myNuc1.codonComp[nucI] / myNuc1.aaComp[myNuc1.dnaCodonTable[nucI]]        
                except:
                    val1 = 0
                try:
                    val2 = myNuc2.codonComp[nucI] / myNuc2.aaComp[myNuc2.dnaCodonTable[nucI]]        
                except:
                    val2 = 0
            else:
                try:
                    val1 = myNuc1.codonComp[nucI] / myNuc1.aaComp[myNuc1.rnaCodonTable[nucI]]        
                except:
                    val1 = 0
                try:
                    val2 = myNuc2.codonComp[nucI] / myNuc2.aaComp[myNuc2.rnaCodonTable[nucI]]        
                except:
                    val2 = 0

            print (' cdn : aa s1   s2   count1   count2')
            print ('{:s} : {:s} {:5.1f} {:5.1f} ({:6d}) ({:6d})'.format(nuc, aa, val1*100, val2*100, myNuc1.codonComp[nuc], myNuc2.codonComp[nuc]))
