######################################################################
######################################################################

#!/usr/bin/env python3
# Name: Darren Lee (dlee214)
# Group Members: Jonah Dionisio (), Eric Huang ()

######################################################################
# CALLERS
#> main()

# CALLEES
#> N/A

# FEATURES

#> class takes in paramters:
#>>> minOrf(int) - imposes a minimum orf length, default 300
#>>> biggestOrfOnly(bool) - imposes that only the longest orf in set of possible orfs that share 1 start postion is valid, default True
#>>> startCodons(set) - imposes valid start codons
#>>> stopCodons(set) - imposese valid stop codons

#> 1 callable method out(self, inSeq) that takes in a sequence parsed by FastaReader.py
#>>> prints frame, start position, end position, and length of each valid orf

######################################################################

'''
########################################################################

initial design document:
https://docs.google.com/document/d/1I2Nmue_ye2uDXxOWn-F50Oszhc8fEV4Lyr2k30qop24/edit?usp=sharing

######################################################################
Ver. 5-6-2024

+ Implemented class OrfFinder()
+ Implemented extra credit parameters
+ Implemented method addSequence()
    + Borrows framework from Lab 04 to purify and concatenate input
+ Implemented method orfParser()
    + Iterates 6 times over fullSeq–once for each of the frames and once for forward and backward
    + Adds valid ORFs to dictionary orfDict
Implemented method biggestOrf()
    + sorts orfDict by length of its values using lambda sort
######################################################################
Ver. 5-8-2024

Implemented internal method _orfDictCleaner()
+ Iterates through full dictionary removing all instances where the length of the value(sequence)is less than the specified minOrf parameter
+ ISSUE: Ran into issue where I could not delete from a dictionary in a loop, getting “RuntimeError: dictionary changed size during iteration”
+ Doing some research led us to find that in Python 3, iterating through myDict.items() returns an iterator. To fix this, I found that I needed to turn it into a list type by list(myDict.items())
######################################################################
Ver. 5-13-2024

Implemented edge cases for leading and trailing ORFs
+ checks if /any/ codon has been recorded yet.
######################################################################
Ver. 5-15-2024

Realized I parsed reverse compliment incorrectly
+ now properly compliments
Realized I did not implement biggest ORF only correctly
+ rewrote entire code
Optimization
+ Instead of iterating over a string 6 times, reduced to three, saving to more variables instead
######################################################################
Ver. 5-16-2024

lab5test.fa showed that I should save duplicate ORFs if those ORFs are found by different frames (1,2, and 3)
+ orfDict now has keys that contain a tuple (startPos, frame)
+ self.out() has been editted to reflect these changes
######################################################################
Ver. 5-20-2024

Removed logical redundancy from inOrfFor and inOrfRev. 
+ instead checks if the start position lists are filled or not.
Improved out()
+ saved certain outputs to variables in out() differently to improve readability. 
+ improved position matching for reverse compliment
+ implemented lambda sort that sorts by length *and* by frame. Frames are sorted after length sort in the following order: +1, +2, +3, -1, -2, -3
  + needed to do some research into how lambda sort works
  + found that I can add multiple sorts with different priority
  + found that I can use if statements inside lambda sort (allows me to separate positive and negative frames, positives are sorted in ascending and negatives in descending)
Prepared file names and placement for final submission
'''

class OrfFinder():
  def __init__(self, longestGene = False, minGene = 300, start = {"ATG"}, stop = {"TAG","TAA","TGA"}):
    self.minOrf = minGene
    self.biggestOrfOnly = longestGene
    self.startCodons = start
    self.stopCodons = stop

  def _seqCleaner(self, inSeq = ""): #> ensures input is DNA and cleans it of whitespace 
    inSeqBuffer = inSeq.upper().replace(" ","")
    inSeq = ""
    for i in inSeqBuffer: #> 
      if (i == "U"):
        raise Exception("Uranine found. This is not DNA!")
      if i in {"A","C","G","T"}:
        inSeq += i
    return inSeq
  
  def _getReverseCompliment(self, inSeq = ""):
    '''
    Caller: self._orfFinder()
    Callee: None

    Keyword Arguments:
    inSeq -> the input, to be copied
    invSeq -> where the reverse compliment is written to

    Psuedocode:
    1) iterate through inSeq and output the compliment of each base to invSeq
    2) Reverse invSeq to get the reverse compliment
    3) return the invSeq as the reverse compliment 

    Notes:
    + utilizes a chain of internal methods denoted by the _ to clean up and organize code
    '''
    invSeq = ""
    for i in inSeq:
      if (i == "A"):
        invSeq += "T"
      elif (i == "C"):
        invSeq += "G"
      elif (i == "G"):
        invSeq += "C"
      elif (i == "T"):
        invSeq += "A"
    invSeq = invSeq[::-1]
    return (invSeq)
      
  def _orfFinder(self, inSeq = ""):
    '''
    Caller: self._out()
    Callee: self._getReverseCompliment()

    Keyword Arguments:
    inSeq -> the cleaned input
    invSeq -> the reverse compliment string
    orfDict -> a dictionary of all valid ORFs
    startPosListFor -> saved list of all forward start positions while iterating
    startPosListRev -> saved list of all reversed start position while iterating
    inOrfFor -> flag variable that helps check for edge cases and non connected stop codons
    inOrfRev -> same as above, but for iterating through the reverse
    x -> range helper variable for reading through different frames
    i -> index helper variable for inSeq and invSeq
    j -> index helper variable for startPosLists 
    
    Psuedocode:
    1) iterate once per frame
    2) check each slice [i:i+3] if start or stop codons
      + if there is a stop codon before a start, assume fragment and save 
      + if there is no stop codon at end, assume fragment
      + when longestOrfOnly is true, assume start codons before a stop codon at the beginning of sequence are not part of longest orf
      + reset startPosLists if stop codon
    3) adds to orfDict if the difference between start position and current posiiton is >= minOrf
    Notes:
    + utilizes a chain of internal methods denoted by the _ to clean up and organize code
    + orfDict is formatted {(startPos,frame):length}
    '''
    invSeq = self._getReverseCompliment(inSeq)

    orfDict = {}

    
    for x in range(0,3): #frame iterator
      startPosListFor = [0] #> has a zero to deal with largest orf fragment 
      startPosListRev = [0]

      for i in range(x,len(inSeq),3):
        #> INSEQ        
        if inSeq[i:i+3] in self.startCodons: #> checks slice against valid start codons 
          startPosListFor.append(i) #> adds start position to list

        elif (inSeq[i:i+3] in self.stopCodons): #> checks slice against valid stop codons or if at EOS  
          if startPosListFor:
            if self.biggestOrfOnly and (i + 3 - startPosListFor[0] >= self.minOrf): #> checks length against minOrf
              orfDict[(startPosListFor[0]+1, x+1)] = (i+3) - startPosListFor[0] #> adds to dict if valid 
            else:
              orfDict.update({(j+1, x+1):(i+3) - j for j in startPosListFor if (i+3-j) >= self.minOrf}) #> adds all to dict if valid
          else: 
            pass
          startPosListFor = [] #> resets possible start positions whenever encoutnering stop codon

        elif (i+3) >= len(inSeq): #> if at end of string and no start/stop codon
          if startPosListFor:
            if self.biggestOrfOnly and (len(inSeq) - startPosListFor[0] >= self.minOrf): #> checks length against minOrf
              orfDict[(startPosListFor[0]+1, x+1)] = len(inSeq) - (startPosListFor[0]) #> adds to dict if valid 
            else:
              orfDict.update({(j+1, x+1):len(inSeq) - j for j in startPosListFor if (len(inSeq) - j >= self.minOrf)}) #> adds all to dict if valid
          else:
            pass

        #> INVSEQ
        if invSeq[i:i+3] in self.startCodons: #> Same for reverse compliment
          startPosListRev.append(i)
        
        elif (invSeq[i:i+3] in self.stopCodons): #> checks slice against valid stop codons or if at EOS  
          if startPosListRev:
            if self.biggestOrfOnly and (i + 3 - startPosListRev[0] >= self.minOrf): #> checks length against minOrf
              orfDict[(startPosListRev[0]+1, -(x+1))] = (i+3) - startPosListRev[0] #> adds to dict if valid 
            else:
              orfDict.update({(j+1, -(x+1)):(i+3) - j for j in startPosListRev if (i+3-(j)) >= self.minOrf}) #> adds all to dict if valid
          else:  
            pass
          startPosListRev = [] #> resets possible start positions whenever encoutnering stop codon
        
        elif i+3 >= len(invSeq): #> if at end of string and no start/stop codon
          if startPosListRev:
            if self.biggestOrfOnly and (len(invSeq) - startPosListRev[0] >= self.minOrf): #> checks length against minOrf
              orfDict[(startPosListRev[0]+1, -(x+1))] = len(invSeq) - (startPosListRev[0]) #> adds to dict if valid 
            else:
              orfDict.update({(j+1, -(x+1)):len(invSeq) - j for j in startPosListRev if (len(invSeq) - j >= self.minOrf)}) #> adds all to dict if valid
          else:
            pass


    return orfDict
  
  def _outDict(self, inSeq=""): 
    '''
    Caller: self._orfFinder()
    Callee: None

    Keyword Arguments:
    inSeq -> the input, to be cleaned
 
    Psuedocode:
    1) print the orfDict form internal method

    Notes:
    + internal method used for testing purposes only
    + utilizes a chain of internal methods denoted by the _ to clean up and organize code
    '''
    print(self._orfFinder(inSeq))

  def out(self, inSeq = ""):
    #print(inSeq)
    '''
    Caller: main()
    Callee: self._seqCleaner(), self._orfFinder()

    Keyword Arguments:
    inSeq -> the input, to be cleaned
    orfDict -> a dictionary of all valid ORFs
    key -> the key for orfDict is saved as the start position
    val -> the val for orfDict is saved as the length of the ORF
    
    Psuedocode:
    1) clean the input string
    2) get the orfDict
    3) output every key:value pair in the dictionary in descending order
    4) check if the key is positive or negative
    5) prints outputs appropriately

    Notes:
    + utilizes a chain of internal methods denoted by the _ to clean up and organize code
    + this method formats everything for easier access and readability in main()
    + Negative frame start and stop positions have to be reversed and matched to their appropriate forward frame positions
    '''
    inSeq = self._seqCleaner(inSeq) #> calls for a clean sequence
    orfDict = self._orfFinder(inSeq) #> calls for valid orf dictionary!
    #self._outDict(inSeq)

    for key in sorted(orfDict, key=lambda key:(-orfDict[key],0 if key[1] > 0 else -key[1] )): #> sorts and outputs in a loop. Sorts in a way that orders frames by +1,+2,+3,-1,-2,-3
      frame = key[1]
      length = orfDict[key]
      startPosition = key[0]
      stopPosition = startPosition + length - 1
      if frame > 0:
        print("{:+d} {:>5d}..{:>5d} {:>5d}".format(frame, startPosition, stopPosition, length))
      else:
        print("{:+d} {:>5d}..{:>5d} {:>5d}".format(frame, len(inSeq) - stopPosition + 1, len(inSeq) - startPosition + 1, length))

