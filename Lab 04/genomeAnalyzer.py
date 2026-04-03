from sequenceAnalysis import NucParams, ProteinParam, FastAreader
def main (fileName=None):
    myReader = FastAreader(fileName) 
    myNuc = NucParams()
    for head, seq in myReader.readFasta() :
        myNuc.addSequence(seq)
        
    '''
    Keyword arguments:
    nucs
        + a sorted dictionary from dnaCodonTable or rnaCodonTable

    todo list / psuedocode
    1) print Mb. convert character count to Mb by multiplying it by 10^-6
    2) print GC content. Add "G" and "C" counts divided by total nuc count
    3) sort dnaCodonTable/rnaCodonTable alphabetically by value in nucs
    '''
    #> sequence length in Mb
    print('sequence length = {:.2f} Mb\n'.format(myNuc.nucCount() * 10**-6))
    print('GC content = {:.1f}%\n'.format( (myNuc.nucComp["G"] + myNuc.nucComp["C"]) / myNuc.nucCount() * 100))
    if myNuc.dnaRaiseFlag:
        nucs = {k: value for k, value in sorted(myNuc.dnaCodonTable.items(), key=lambda item: item[1])}
    else:
        nucs = {k: value for k, value in sorted(myNuc.rnaCodonTable.items(), key=lambda item: item[1])}


    '''
    Keyword arguments:
    nucs
        + alphabetically sorted codons by their associated amino acid
    nucI
        + to be used as codon item in nucs
    nuc
        + same as nucI (the current codon)
        + to be passed to print statement
    aa
        + amino acid associated with current codon
        + to be passed to print statement
    val
        + codon count / associated amino acid count
        + to be passed to print statement

    todo list / pseudocode
    1) iterate over all possible codons
    2) check if it exists in current composition
    3) set nuc to nucI
    4) set aa to associated amino acid
    5) depending on dnaRaiseFlag, calculate val by codon count / associated amino acid count
    6) display codon count for nucI
    '''
    # calculate relative codon usage for each codon and print
    for nucI in nucs:
        if myNuc.codonComp[nucI]:        
            nuc = nucI
            aa = nucs.get(nucI)
            if myNuc.dnaRaiseFlag:
                val = myNuc.codonComp[nucI] / myNuc.aaComp[myNuc.dnaCodonTable[nucI]]        
            else:
                val = myNuc.codonComp[nucI] / myNuc.aaComp[myNuc.rnaCodonTable[nucI]]
            print ('{:s} : {:s} {:5.1f} ({:6d})'.format(nuc, aa, val*100, myNuc.codonComp[nuc]))

if __name__ == "__main__":
    main() # make sure to change this in order to use stdin
    