import numpy as np
from pyqubo import Binary
from pyqubo import Spin
from pyqubo import Array
import itertools as it
import pickle

days = 7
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
    for j in range(0,4):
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

# minimum shift repetition constraint
for i in range(n*days):
    (a,b) = valToInd(i)
    (c,d) = valToInd((i+1)%(n*days))
    (e,f) = valToInd((i-1)%(n*days))
    for j in range(0,4):
        xi = vars[a,b,j]
        xim = vars[e,f,j]
        xip = vars[c,d,j]

        H += (4*xi+-4*xi*xim+4*xim*xip+-4*xi*xip)
        optVal += 0
        # gap = 4

# maximum shift repetition constraint
for i in range(n*days):
    indList = []
    for j in range(smax+1):
        indList.append(valToInd((i+j)%(n*days)))  
    for j in range(0,4): 
        (x1,y1) = indList[0]
        xi = vars[x1,y1,j]
        (x2,y2) = indList[1]
        xi1 = vars[x2,y2,j]
        (x3,y3) = indList[2]
        xi2 = vars[x3,y3,j]
        (x4,y4) = indList[3]
        xi3 = vars[x4,y4,j]
        (x5,y5) = indList[4]
        xi4 = vars[x5,y5,j]

        x5 = Binary("sMax"+str(i)+","+str(j)+",1")
        x6 = Binary("sMax"+str(i)+","+str(j)+",2")
        x0 = xi;x1 = xi1; x2 = xi2; x3 = xi3; x4 = xi4

        H += (4.0*x6+12.0*x5+4.0*x0*x3+-4.0*x0*x6+4.0*x1*x2+4.0*x1*x4+-8.0*x1*x5+4.0*x1*x6+4.0*x2*x4+-8.0*x2*x5+4.0*x2*x6+-4.0*x3*x6+-8.0*x4*x5+4.0*x4*x6+-8.0*x5*x6)/2
        optVal += 0  
        # gap = 2  
   
# weekend same shift constraint
for i in range(n):
        for k in range(0,4):
            H += 4*vars[i,days-1,k] + 4*vars[i,days-2,k] - 8*vars[i,days-1,k]*vars[i,days-2,k]
            optVal += 0
            # gap = 4

# shift order constraint
for i in range(n*days):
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

# enough free days
for i in range(n*days):
    rel = np.ndarray(shape=2*days, dtype=object)
    for j in range(2*days):
        (a,b) = valToInd((i+j)%(n*days))
        rel[j] = vars[a,b,0]
    s1 = Binary("free"+str(i)+",1")
    s2 = Binary("free"+str(i)+",2")
    s3 = Binary("free"+str(i)+",3")
    s4 = Binary("free"+str(i)+",4")
    H += ((sum(rel)-s1-2*s2-4*s3-8*s4-2)**2)/16
    optVal += 0
    # gap = 0.0625

model = H.compile()
ising = model.to_ising()

# some analysis data of the model
print()
print("Analyse:")
varsDegree = {}
isingL, isingQ, iOffset = model.to_ising()
qubo = model.to_qubo()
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
print(qubo[1])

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
print()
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