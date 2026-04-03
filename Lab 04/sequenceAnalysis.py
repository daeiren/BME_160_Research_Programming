class NucParams:
    rnaCodonTable = {
    # RNA codon table
    # U
    'UUU': 'F', 'UCU': 'S', 'UAU': 'Y', 'UGU': 'C',  # UxU
    'UUC': 'F', 'UCC': 'S', 'UAC': 'Y', 'UGC': 'C',  # UxC
    'UUA': 'L', 'UCA': 'S', 'UAA': '-', 'UGA': '-',  # UxA
    'UUG': 'L', 'UCG': 'S', 'UAG': '-', 'UGG': 'W',  # UxG
    # C
    'CUU': 'L', 'CCU': 'P', 'CAU': 'H', 'CGU': 'R',  # CxU
    'CUC': 'L', 'CCC': 'P', 'CAC': 'H', 'CGC': 'R',  # CxC
    'CUA': 'L', 'CCA': 'P', 'CAA': 'Q', 'CGA': 'R',  # CxA
    'CUG': 'L', 'CCG': 'P', 'CAG': 'Q', 'CGG': 'R',  # CxG
    # A
    'AUU': 'I', 'ACU': 'T', 'AAU': 'N', 'AGU': 'S',  # AxU
    'AUC': 'I', 'ACC': 'T', 'AAC': 'N', 'AGC': 'S',  # AxC
    'AUA': 'I', 'ACA': 'T', 'AAA': 'K', 'AGA': 'R',  # AxA
    'AUG': 'M', 'ACG': 'T', 'AAG': 'K', 'AGG': 'R',  # AxG
    # G
    'GUU': 'V', 'GCU': 'A', 'GAU': 'D', 'GGU': 'G',  # GxU
    'GUC': 'V', 'GCC': 'A', 'GAC': 'D', 'GGC': 'G',  # GxC
    'GUA': 'V', 'GCA': 'A', 'GAA': 'E', 'GGA': 'G',  # GxA
    'GUG': 'V', 'GCG': 'A', 'GAG': 'E', 'GGG': 'G',  # GxG
    }
    dnaCodonTable = {key.replace('U','T'):value for key, value in rnaCodonTable.items()}

    def __init__ (self, inString=''):
        '''
        Keyword arguments:
        inString
            + original data input
        self.nucComp
            + dictionary of all possible nucleotides and counts
        self.aaComp
            + dicitonary of all possible amino acids and counts
        self.codonComp
            + dictionary of all possible codons and counts
            + dependent on dnaRaisedFlag
        self.fullString
            + running full data, may delete later

        todo list / pseudocode
        1) check if dna or rna
        2) fill self.nucComp, self.aaComp, self.codonComposition with 0s
        3) invoke addSequence to do all the cleaning and updating work
        '''
        
        #> Let's us know if the string is dna or rna by raising bool
        self.dnaRaiseFlag = False
        for i in inString.upper():
            if i == "T":
                self.dnaRaiseFlag = True

        #> aaCompositionDict = {"F":0, "S":0, ... }
        self.aaComp = {value:0 for key, value in NucParams.rnaCodonTable.items()}
            
        #> self.codonComp = {"AUG":0, ... }
        if self.dnaRaiseFlag:
            self.codonComp = {key:0 for key, value in NucParams.dnaCodonTable.items()}
        else:
            self.codonComp = {key:0 for key, value in NucParams.rnaCodonTable.items()}

        #> self.nucComp = {"A":0,"C":0, ... }
        self.nucComp = {nuc:0 for nuc in {"A","C","G","T","U","N"}}
    
        #> passes our inString to addSequence
        #self.fullString = ""
        self.addSequence(inString) #> invoke addSequence to update dictionaries and add to self.fullString
        
    def addSequence (self, inSeq):
        '''Adds inSeq to self.fullString
        Keyword arguments:
        inSeq
            + dirty input
        inSeqBuffer
            + a buffer string to be cleaned for correct nucleotide composition
        self.nucComp
            + dictionary of all possible nucleotides and counts
        self.aaComp
            + dicitonary of all possible amino acids and counts
        self.codonComp
            + dictionary of all possible codons and counts
            + dependent on dnaRaisedFlag
        self.fullString
            + running full data, may delete later

        todo list / psuedocode
        1) Purify string. 
        2) Iterate over cleaned string every 3 items
        3) If valid codon, increment codon count
        4) If valid codon, increment corresponding amino acid count
        5) Concatenate clean inSeq to running self.fullString
        '''
        #> Purify inSeq String -> capitalize, remove " " and non-codon items
        inSeqBuffer = inSeq.upper().replace(" ","")
        for i in inSeqBuffer: #> 
            if i in {"A","C","G","T","U","N"}:
                inSeq += i
                self.nucComp[i] += 1 #> Updates nucCompositionDict

        #> update aaCompositionDict, codonCompositionDict
        for i in range(0, len(inSeq), 3):
            if self.dnaRaiseFlag:
                if inSeq[i:i+3] in NucParams.dnaCodonTable:
                    self.aaComp[NucParams.dnaCodonTable[inSeq[i:i+3]]] += 1
                    self.codonComp[inSeq[i:i+3]] += 1
            else:
                if inSeq[i:+i+3] in NucParams.rnaCodonTable:
                    self.aaComp[NucParams.rnaCodonTable[inSeq[i:i+3]]] += 1
                    self.codonComp[inSeq[i:i+3]] += 1

        #> concatenates cleaned inSeq to the stored fullString        
        #self.fullString += inSeq

    def aaComposition(self):
        '''
        Keyword arguments:
        self.aaComp
            + updated by addSequence
        
        Output:
        Returns a dictionary of key = amino acid, value = count 
        '''

        return self.aaComp
    
    def nucComposition(self):
        '''
        Keyword arguments:
        self.nucCOmpositionDict
            + updated by addSequence
        
        Output:
        Returns a dictionary of key = nucleotide, value = count
        '''
        return self.nucComp
    
    def codonComposition(self):
        '''
        Keyword arguments:
        self.codonComp
            + updated by addSequence
        
        Output:
        Returns a dicitonary of key = codon, value = count
        
        '''
        return self.codonComp
    
    def nucCount(self):
        '''
        Keyword arguments:
        self.nucComp
            + updated by addSequence
        
        Output:
        Returns sum of values in self.nucCOmpositionDict
        '''
        return sum(self.nucComp.values())
    

import sys
class FastAreader :
    ''' 
    Define objects to read FastA files.
    
    instantiation: 
    thisReader = FastAreader ('testTiny.fa')
    usage:
    for head, seq in thisReader.readFasta():
        print (head,seq)
    '''
    def __init__ (self, fname=None):
        '''contructor: saves attribute fname '''
        self.fname = fname
            
    def doOpen (self):
        ''' Handle file opens, allowing STDIN.'''
        if self.fname is None:
            return sys.stdin
        else:
            return open(self.fname)
        
    def readFasta (self):
        ''' Read an entire FastA record and return the sequence header/sequence'''
        header = ''
        sequence = ''
        
        with self.doOpen() as fileH:
            
            header = ''
            sequence = ''
            
            # skip to first fasta header
            line = fileH.readline()
            while not line.startswith('>') :
                line = fileH.readline()
            header = line[1:].rstrip()

            for line in fileH:
                if line.startswith ('>'):
                    yield header,sequence
                    header = line[1:].rstrip()
                    sequence = ''
                else :
                    sequence += ''.join(line.rstrip().split()).upper()

        yield header,sequence

class ProteinParam :
# These tables are for calculating:
#     molecular weight (aa2mw), along with the mol. weight of H2O (mwH2O)
#     absorbance at 280 nm (aa2abs280)
#     pKa of positively charged Amino Acids (aa2chargePos)
#     pKa of negatively charged Amino acids (aa2chargeNeg)
#     and the constants aaNterm and aaCterm for pKa of the respective termini
#  Feel free to move these to appropriate methods as you like

# As written, these are accessed as class attributes, for example:
# ProteinParam.aa2mw['A'] or ProteinParam.mwH2O

    aa2mw = {
        'A': 89.093,  'G': 75.067,  'M': 149.211, 'S': 105.093, 'C': 121.158,
        'H': 155.155, 'N': 132.118, 'T': 119.119, 'D': 133.103, 'I': 131.173,
        'P': 115.131, 'V': 117.146, 'E': 147.129, 'K': 146.188, 'Q': 146.145,
        'W': 204.225,  'F': 165.189, 'L': 131.173, 'R': 174.201, 'Y': 181.189
        }

    mwH2O = 18.015
    aa2abs280= {'Y':1490, 'W': 5500, 'C': 125}

    aa2chargePos = {'K': 10.5, 'R':12.4, 'H':6}
    aa2chargeNeg = {'D': 3.86, 'E': 4.25, 'C': 8.33, 'Y': 10}
    aaNterm = 9.69
    aaCterm = 2.34

    def __init__ (self, protein):
        '''
        When initialized, it takes in the protein sequence--given that the sequence is correct and well formatted--
        and formats it into a dictionary called self.CompositionDict
        '''
        self.protein = protein
        self.aaCompositionDict = {}
        for i in ProteinParam.aa2mw.keys():
            self.aaCompositionDict[i] = 0
        for i in self.protein:
            if i.upper() in list(ProteinParam.aa2mw.keys()):
                    self.aaCompositionDict[i.upper()] += 1

                
        #print(self.aaCompositionDict)

    def aaCount (self):
        '''
        Outputs the number of proteins seen in the string
        '''
        return sum(self.aaComposition().values()) #> sums the values in the dicitonary

    def pI (self, precision=2):
        '''
        Finds the isoelectric point and outputs the pH that returns the most neutral charge via __charge__()
        + Implemented precision argument with a default of 2 (2 decimal places).
        + Currently iterates over all pH values
        '''
        '''
        high = 0
        low = 0
        
        mid = (high + low) / 
        
        '''
        pHBuilder = 0 #> Our iterable
        pHWinner = 0 #> Stores the current leading pH that returns the most neutral charge via __charge__()
        pHWinnerScore = self._charge_(0.00) #> Stores the current leading pH's score
        while pHBuilder <= 14.00: 
            if abs(self._charge_(pHBuilder)) < pHWinnerScore:
                pHWinner = pHBuilder
                pHWinnerScore = abs(self._charge_(pHBuilder))
            else:
                pass
            pHBuilder += 10**(-precision) 
        return pHWinner
        
    def aaComposition (self):
        '''
        Returns a dictionary showing available amino acids in keys and counts of each amino acid in values. 
        '''
        #print(self.aaCompositionDict)
        return self.aaCompositionDict
    def _charge_ (self, pH):
        '''
        Calculates the net charge. The code is broken into 2 parts--finding the positive charge and negative charge. This
        method implements the formula given above.
        + Attempts to utilize pythonic coding by having for loops within sum() funciton.
        '''
        self.pH = pH
        self.positiveChargeUnion = set(self.aaComposition()) & set(ProteinParam.aa2chargePos) #> Unions the present positively charged amino acids
        self.negativeChargeUnion = set(self.aaComposition()) & set(ProteinParam.aa2chargeNeg) #> Unions the present negatively charged amino acids
        #> The following implements the formula for calculating net charge as given above
        self.positiveCharge = (10**ProteinParam.aaNterm / (10**ProteinParam.aaNterm + 10**self.pH) ) + sum( self.aaComposition()[key] * ( 10**ProteinParam.aa2chargePos[key] / (10**ProteinParam.aa2chargePos[key] + 10**self.pH)) for key in self.positiveChargeUnion)
        self.negativeCharge = (10**self.pH / (10**ProteinParam.aaCterm + 10**self.pH) ) + sum( self.aaComposition()[key] * ( 10**self.pH / (10**ProteinParam.aa2chargeNeg[key] + 10**self.pH)) for key in self.negativeChargeUnion)
        self.netCharge = self.positiveCharge - self.negativeCharge
        return self.netCharge

    def molarExtinction (self, Cysteine = True):
        '''
        Returns the molar extinction coefficient given by the formula given above.
        + Attempts to use pythonic coding conventions.
        '''
        self.molarExtinctionCoefficient = sum( (self.aaComposition()[key] * ProteinParam.aa2abs280[key]) for key in self.aaComposition() if key in ProteinParam.aa2abs280)
        return self.molarExtinctionCoefficient

    def massExtinction (self, Cysteine = True):
        myMW =  self.molecularWeight()
        return (self.molarExtinction() / myMW) if myMW else 0.0

    def molecularWeight (self):
        '''
        Calculates the molecular weight by taking from the molecular weight dictionary in Protein Param
        '''
        self.totalMolecularWeight = ProteinParam.mwH2O + (sum( self.aaComposition()[key] * (ProteinParam.aa2mw[key] - ProteinParam.mwH2O) for key in self.aaComposition()))
        return self.totalMolecularWeight