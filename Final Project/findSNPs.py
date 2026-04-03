
# Assumes sequence are valid and aligned

class SnpFinder():
  def __init__(self, reference = "", population1 = "", population2 = ""):
    self.ref = reference
    self.pop1 = population1
    self.pop2 = population2
  
  def _getMap(self):
    self.difDict = {}
    i = 0
    while (i < len(self.ref)):
      
      i += 1 #iterator

  
