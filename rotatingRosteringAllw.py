import numpy as np
from pyqubo import Binary
from pyqubo import Spin
from pyqubo import Array
import itertools as it
import pickle

days = 6
n = 8
shifts = 4
smin = 2 
smax = 4

optVal = 0

shiftTable = np.array([[2,2,2,2,2,4,4],
                       [2,2,2,2,2,2,2],
                       [2,2,2,2,2,1,1],
                       [2,2,2,2,2,1,1]])

#vars = Array.create("v", shape=(n,days,shifts), vartype="SPIN")
vars = Array.create("v", shape=(n,days,shifts), vartype="BINARY")
H = 0*vars[0,0,0] + 0*vars[0,0,0]*vars[0,0,1]

# one hot encoding constraint
for i in range(n):
    for j in range(days):
            H += 2*((sum(vars[i,j])-1)**2)
            optVal += 0
            # gap: 2

# shift requirements constraint
for i in range(days):
    for j in range(1,4):
        if shiftTable[j,i] == 4:
            H += ((sum(vars[:,i,j])-shiftTable[j,i])**2)*2
            optVal += 0
            # gap = 2
        if shiftTable[j,i] == 2:
            H += ((sum(vars[:,i,j])-shiftTable[j,i])**2)*2
            optVal += 0
            # gap = 2
        if shiftTable[j,i] == 1:
            H += ((sum(vars[:,i,j])-shiftTable[j,i])**2)*2
            optVal += 0
            # gap = 2

# function to convert continuos index into 2d index
def valToInd(x):
    return (x//days,x%days)

# comb min+max
fac = (1/3)
for i in range(n*(days+1)):
    indList = []
    if i%(days+1) == 0 or i%(days+1) == 1 or i%(days+1) == 6: # Mo-Fr no We | Di-Sa no We | So-Do no We
        for j in range(smax+1):
            if i%(days+1) == 6:
                indList.append(valToInd((i-(i//7)-1+j)%(n*days)))
            else:
                indList.append(valToInd((i+j-(i//7))%(n*days)))
        for j in range(1,4):
            vList = []
            for k in range(smax+1):
                (x,y) = indList[k]
                vList.append(vars[x,y,j])
            
            [x0,x1,x2,x3,x4] = vList
            x5 = Binary("comb"+str(i)+","+str(k))

            H += fac*(4.0*x1+-4.0*x0+4.0*x3+-4.0*x5+-4.0*x4+8.0*x2+-4.0*x0*x1+4.0*x0*x2+4.0*x0*x4+4.0*x0*x5+-8.0*x1*x2+4.0*x1*x3+-8.0*x2*x3+4.0*x2*x4+-4.0*x2*x5+-4.0*x3*x4+4.0*x4*x5)
            optVal += -1.33
            # gap = 1.33
    if i%(days+1) == 2: # Mi-So We 3-4
        for k in range(1,4):
            vList = []
            for j in range(smax):
                if i > 6:
                    (a,b) = valToInd((i-i//7+j)%(n*days))
                else:
                    (a,b) = valToInd((i+j)%(n*days))
                vList.append(vars[a,b,k])
            [x0,x1,x2,x3] = vList 
            x4 = Binary("comb"+str(i)+","+str(k))

            H += fac*(4.0*x2+4.0*x4+4.0*x1+4.0*x0*x2+4.0*x0*x3+-4.0*x0*x4+-4.0*x1*x2+4.0*x1*x3+-4.0*x1*x4+-4.0*x2*x4+-4.0*x3*x4)
            optVal += 0
            # gap = 1.33
    if i%(days+1) == 3: # Do-Mo We 2-3
        for k in range(1,4):
            vList = []
            for j in range(smax):
                if i > 6:
                    (a,b) = valToInd((i-i//7+j)%(n*days))
                else:
                    (a,b) = valToInd((i+j)%(n*days))
                vList.append(vars[a,b,k])
            [x0,x1,x2,x3] = vList 
            x4 = Binary("comb"+str(i)+","+str(k))

            H += fac*(4.0*x0+-4.0*x2+-4.0*x4+-4.0*x3+4.0*x1+-4.0*x0*x1+4.0*x0*x2+-4.0*x0*x4+-4.0*x1*x2+4.0*x2*x3+4.0*x2*x4+4.0*x3*x4)
            optVal += -1.33
            # gap = 1.33
    if i%(days+1) == 4: # Fr-Di We 1-2
        for k in range(1,4):
            vList = []
            for j in range(smax):
                if i > 6:
                    (a,b) = valToInd((i-i//7+j)%(n*days))
                else:
                    (a,b) = valToInd((i+j)%(n*days))
                vList.append(vars[a,b,k])
            [x0,x1,x2,x3] = vList 
            x4 = Binary("comb"+str(i)+","+str(k))

            H += fac*(-4.0*x0+4.0*x2+-4.0*x4+-4.0*x3+4.0*x1+4.0*x0*x3+4.0*x0*x4+-4.0*x1*x2+4.0*x1*x3+-4.0*x1*x4+-4.0*x2*x3+4.0*x3*x4)
            optVal += -1.33
            # gap = 1.33
    if i%(days+1) == 5: # Sa-Mi We 0-1
        for k in range(1,4):
            vList = []
            for j in range(smax):
                if i > 6:
                    (a,b) = valToInd((i-i//7+j)%(n*days))
                else:
                    (a,b) = valToInd((i+j)%(n*days))
                vList.append(vars[a,b,k])
            [x0,x1,x2,x3] = vList 
            x4 = Binary("comb"+str(i)+","+str(k))

            H += fac*(4.0*x2+4.0*x4+4.0*x1+4.0*x0*x2+4.0*x0*x3+-4.0*x0*x4+-4.0*x1*x2+4.0*x1*x3+-4.0*x1*x4+-4.0*x2*x4+-4.0*x3*x4)
            optVal += 0
            # gap = 1.33

# shift order constraint
for i in range(n*(days)):
    (a,b) = valToInd(i)
    (c,d) = valToInd((i+1)%(n*days))

    [x0,x1,x2,x3] = vars[a,b,:] 
    [x4,x5,x6,x7] = vars[c,d,:]

    # night shifts 
    H += 2*x3+-2*x7*x3+-2*x4*x3+4*x4*x7
    optVal += 0
    # gap = 2

    # late shifts 
    H += (4*x2*x5)
    optVal += 0
    # gap = 4

# new comb min+max+daysOff (7 - 1)
fac = (1/4.5)
for i in range(n*(days)):

    rel = np.ndarray(shape=days, dtype=object)
    for j in range(days):
        (a,b) = valToInd((i+j)%(n*days))
        rel[j] = vars[a,b,0]
    [x0,x1,x2,x3,x4,x5] = rel.tolist()
    if i%(days) == 0: # Mo - So
        x6 = Binary("combMinMaxDayOff"+str(i))

        H += fac*(2.0*x1+2.0*x0+2.0*x5+2.0*x3-2.0*x0*x1+2.0*x0*x2+2.0*x0*x5+-4.0*x0*x6+-4.0*x1*x2+2.0*x1*x3+-4.0*x2*x3+4.0*x2*x4+2.0*x2*x6+-4.0*x3*x4+2.0*x3*x5+-2.0*x4*x5+2.0*x4*x6+-4.0*x5*x6)
        optVal += -0.44
        # gap = 0.44
    if i%(days) == 1: # Di - Mo
        x6 = Binary("combMinMaxDayOff"+str(i)+",1")
        x7 = Binary("combMinMaxDayOff"+str(i)+",2")

        H += fac*(4.0*x3+8.0*x7+4.0*x1+-4.0*x5+-4.0*x0*x1+4.0*x0*x2+-4.0*x0*x7+-8.0*x1*x2+4.0*x1*x3+4.0*x1*x6+-4.0*x1*x7+-8.0*x2*x3+4.0*x2*x4+4.0*x2*x5+4.0*x2*x6+-4.0*x3*x6+4.0*x3*x7+-4.0*x4*x6+4.0*x4*x7+4.0*x5*x6+-8.0*x6*x7)
        optVal += -0.89
        # gap = 0.89
    if i%(days) == 2: # Mi - Di
        x6 = Binary("combMinMaxDayOff"+str(i)+",1")
        x7 = Binary("combMinMaxDayOff"+str(i)+",2")

        H += fac*(-8.0*x3+-4.0*x0+-4.0*x7+4.0*x1+-4.0*x6+4.0*x2+8.0*x5+4.0*x4+-4.0*x0*x1+4.0*x0*x2+4.0*x0*x3+4.0*x0*x6+-8.0*x1*x2+4.0*x1*x3+-4.0*x1*x6+4.0*x1*x7+4.0*x2*x5+-4.0*x2*x7+-4.0*x3*x4+4.0*x3*x5+4.0*x3*x6+4.0*x3*x7+-8.0*x4*x5+4.0*x4*x6+-8.0*x5*x6+-4.0*x5*x7+4.0*x6*x7)
        optVal += -1.78
        # gap = 0.89
    if i%(days) == 3: # Do - Mi
        x6 = Binary("combMinMaxDayOff"+str(i)+",1")
        x7 = Binary("combMinMaxDayOff"+str(i)+",2")

        H += fac*(-4.0*x0+12.0*x7+4.0*x1+4.0*x4+-4.0*x0*x1+4.0*x0*x2+4.0*x0*x3+4.0*x0*x6+-4.0*x0*x7+-4.0*x1*x2+4.0*x1*x4+-4.0*x1*x7+4.0*x2*x4+4.0*x2*x5+-4.0*x2*x6+4.0*x2*x7+-4.0*x3*x4+4.0*x3*x5+-4.0*x3*x7+-4.0*x4*x6+-8.0*x4*x7+-4.0*x5*x6)
        optVal += -0.89
        # gap = 0.89
    if i%(days) == 4: # Fr - Do
        x6 = Binary("combMinMaxDayOff"+str(i)+",1")
        x7 = Binary("combMinMaxDayOff"+str(i)+",2")

        H += fac*(8.0*x3+4.0*x0+-4.0*x7+-4.0*x1+-4.0*x5+-4.0*x6+8.0*x4+4.0*x0*x3+-4.0*x0*x6+-4.0*x0*x7+4.0*x1*x3+4.0*x1*x6+-8.0*x2*x3+4.0*x2*x4+4.0*x2*x6+-8.0*x3*x4+4.0*x3*x5+-4.0*x3*x6+-4.0*x3*x7+-4.0*x4*x5+-4.0*x4*x6+4.0*x5*x7+4.0*x6*x7)
        optVal += -1.78
        # gap = 0.89
    if i%(days) == 5: # Sa - Fr
        x6 = Binary("combMinMaxDayOff"+str(i))

        H += fac*(2.0*x2+2.0*x0+2.0*x4+2.0*x5+-2.0*x0*x1+2.0*x0*x2+2.0*x0*x5+-4.0*x0*x6+-4.0*x1*x2+4.0*x1*x3+2.0*x1*x6+-4.0*x2*x3+2.0*x2*x4+-4.0*x3*x4+2.0*x3*x5+2.0*x3*x6+-2.0*x4*x5+-4.0*x5*x6)
        optVal += -0.44
        # gap = 0.44

for i in range(n):

    rel = np.ndarray(shape=days+1, dtype=object)
    for j in range(days+1):
        (a,b) = valToInd((i*days-1+j)%(n*days))
        rel[j] = vars[a,b,0]
    [x0,x1,x2,x3,x4,x5,x6] = rel.tolist()
    x7 = Binary("combMinMaxDayOff"+str(i)+",e1")
    x8 = Binary("combMinMaxDayOff"+str(i)+",e2")

    H += fac*(2.0*x4+-2.0*x0+2.0*x2+2.0*x3+6.0*x7+4.0*x5+2.0*x0*x2+2.0*x0*x3+-2.0*x0*x5+-4.0*x0*x7+4.0*x0*x8+-4.0*x1*x2+4.0*x1*x3+-2.0*x1*x7+2.0*x1*x8+-4.0*x2*x3+2.0*x2*x4+-2.0*x3*x4+2.0*x3*x5+2.0*x3*x6+-2.0*x3*x7+-2.0*x3*x8+-2.0*x4*x5+2.0*x4*x6+-2.0*x4*x8+2.0*x5*x7+-4.0*x5*x8+-2.0*x6*x8+-4.0*x7*x8)
    optVal += -0.44
    # gap = 0.44

model = H.compile()
ising = model.to_ising()
qubo = model.to_qubo()

# some analysis data of the model
print()
print("Analyse:")
varsDegree = {}
isingL, isingQ, iOffset = model.to_ising()
varsL = []
for l in isingL.keys():
    varsL.append(l)

va = []
vb = []
varsQ = []
for q in isingQ.keys():
    varsQ.append(q)
    (a,b) = q
    try:
        print(isingQ[(b,a)])
    except:
        pass
    varsL.append(a)
    varsL.append(b)
    va.append(a)
    vb.append(b)
    if a in varsDegree.keys():
        varsDegree[a] = varsDegree[a] + 1
    else:
        varsDegree[a] = 1
    if b in varsDegree.keys():
        varsDegree[b] = varsDegree[b] + 1
    else:
        varsDegree[b] = 1

print("Number of Variables:", len(set(varsL)))

degrees = np.sort(np.array(list(set(list(varsDegree.values())))))
print("Max Degrees: ", degrees)

degL = len(degrees)
vMaxDegrees = np.zeros(degL)

for k in varsDegree.keys():
    for i in range(degL):
        if varsDegree[k] == degrees[i]:
            vMaxDegrees[i] += 1
print("Variables with max degrees:", vMaxDegrees)

print("Counts of max degrees: ", vMaxDegrees)

print("Number of coupled Variables:", len(set(varsQ)))

print("Opt Value:")
print(optVal)

print("Ising offset:")
print(iOffset)

print()
print("Value analysis:")
valuesL = list(ising[0].values())
valuesQ = list(ising[1].values())
print(f"Max values L:")
if len(valuesL) > 0:
    print(list(sorted(list(set(valuesL)),reverse=True))[0])
print(f"Min values L:")
if len(valuesL) > 0:
    print(list(sorted(list(set(valuesL)),reverse=False))[0])

print("Max values Q:")
if len(valuesQ) > 0:
    print(list(sorted(list(set(valuesQ)),reverse=True))[0])
print("Min values Q:")
if len(valuesQ) > 0:
    print(list(sorted(list(set(valuesQ)),reverse=False))[0])

with open("rotatingRosteringIsing.pkl", "wb+") as f:
    pickle.dump(ising, f)

with open("rotatingRosteringQubo.pkl", "wb+") as f:
    pickle.dump(qubo, f)