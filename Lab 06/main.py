#!/usr/bin/env python3
# Name: Your full name (cruzid)
# Group Members: List full names (cruzids) or “None”

import sys
class FastAreader :
    
    def __init__ (self, fname=''):
        '''contructor: saves attribute fname '''
        self.fname = fname
            
    def doOpen (self):
        if self.fname == '':
            return sys.stdin
        else:
            return open(self.fname)
        
    def readFasta (self):
        
        header = ''
        sequence = ''
        
        with self.doOpen() as fileH:
            
            header = ''
            sequence = ''
            
            # skip to first fasta header
            line = fileH.readline()
            while not line.startswith('>') :
                if not line: # we are at EOF
                    return header, sequence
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

########################################################################
# Main
# Here is the main program
# 
########################################################################

from findUnique import FindUnique

def main(inCL=''):
    ''' '''
    myReader = FastAreader(inCL)
    print(inCL)
    myObj = FindUnique()
    for head, seq in myReader.readFasta():
        myObj.addObject(head, seq)
    
    myObj.out()

if __name__ == "__main__":
    main()  
