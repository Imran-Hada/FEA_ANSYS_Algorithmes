import Elements
import numpy as np

#création des parametres

vecMate = []
vecMate.append(200000)
vecMate.append(0.3)
matCoord = np.zeros((3,2))
matCoord[0][0] = 5 # x1 
matCoord[0][1] = 0 # y1
matCoord[1][0] = 6 # x2 
matCoord[1][1] = 0 # y2
matCoord[2][0] = 6 # x3
matCoord[2][1] = 0.25 # y3
matke = np.zeros((6,6))

#print(vecMate)
#print(matCoord)
#print(matke)
Elements.elementT3(matCoord,vecMate, matke)

print(matke)