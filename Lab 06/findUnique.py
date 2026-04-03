class FindUnique():

  def __init__(self):
    self.tRNASeqDict = {}
    self.tRNAHeaderDict = {}
    self.tRNASetDict = {}

  def _getCleanObject(self,inSeq=""):
    objectBuffer = ""
    for i in inSeq:
      if (i in {"-","_","."}) == False:
        objectBuffer += i
      else:
        pass
    return objectBuffer
  
  def _getSubstringSet(self, inSeq = ""):
    # Found this method by iterating over slices here:
    # https://www.geeksforgeeks.org/python-get-all-substrings-of-given-string/#
    tRNAset = [inSeq[i:j] for i in range(len(inSeq)) for j in range(i + 1, len(inSeq) + 1)]
    return set(tRNAset)
  
  def _getUnique(self, objPosition = 0): 
    otherSetBuffer = [self.tRNASetDict[i] for i in range(len(self.tRNASetDict)) if i != objPosition]
    otherSetUnion = set().union(*otherSetBuffer)
    return list(self.tRNASetDict[objPosition] - otherSetUnion)

  def _getEssential(self, objPosition = 0):
    unique = sorted(self._getUnique(objPosition))
    uniqueBuffer = list(unique) # makes a copy of the list

    for i in uniqueBuffer:
      for j in uniqueBuffer:
        if (i != j) and (i in j):
          try:
            unique.remove(j)
          except:
            pass
    return unique

  def _getPositionList(self, objPosition = 0):
    posList = []
    for i in sorted(self._getEssential(objPosition), key=lambda x:self.tRNASeqDict[objPosition].find(x)):
      for j in range(len(self.tRNASeqDict[objPosition]) - len(i) + 1):
        if self.tRNASeqDict[objPosition][j:j+len(i)] == i:
          posList.append((j,i))
    return sorted(posList)

  def addObject(self, header = "", inSeq=""):
    self.tRNASeqDict[len(self.tRNASeqDict)] = self._getCleanObject(inSeq)
    self.tRNASetDict[len(self.tRNASetDict)] = self._getSubstringSet(self._getCleanObject(inSeq))
    self.tRNAHeaderDict[len(self.tRNAHeaderDict)] = header.replace(" ","")

  def out(self):
    for foo in sorted(self.tRNASeqDict, key=lambda x:self.tRNAHeaderDict[x]):
      print(self.tRNAHeaderDict[foo])
      print(self.tRNASeqDict[foo])
      
      for x, y in self._getPositionList(foo):
        builder = ""

        for z in range(x):
          builder += "."

        builder += y
        print(builder)
        
