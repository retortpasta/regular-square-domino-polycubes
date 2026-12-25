"""A direct, non-recursive parametrization of the volume-36 minimizers."""
from math import comb
import itertools as it
import json
from check import ROOT, orbit, normalize, require


def rectangles():
    # Use positive coordinate directions along the two sides a and b.
    # For square hubs, swapping axes would count each labeling twice.
    for a,b in ((2,2),(2,3),(3,3)):
        for i,j,k in it.permutations(range(3)):
            if a==b and i>j:
                continue
            frame=set()
            def point(x,y,z=0):
                p=[0,0,0]
                p[i],p[j],p[k]=x,y,z
                return tuple(p)
            for x in range(a+1):
                for y in range(b+1):
                    if x in (0,a) or y in (0,b):
                        frame.add(point(x,y))
            extensions=[]
            for x,y in it.product((0,a),(0,b)):
                for dx,dy,dz in ((1 if x else -1,0,0),(0,1 if y else -1,0),(0,0,1),(0,0,-1)):
                    frame.add(point(x+dx,y+dy,dz))
                    extensions.append(point(x+2*dx,y+2*dy,dz*2))
            for extra in it.combinations(extensions,36-len(frame)):
                yield normalize(frame.union(extra))


def main():
    shapes=set()
    for item in map(json.loads,(ROOT/'data/minima.jsonl').read_text().splitlines()):
        if len(item['cells'])==36:
            shapes.update(set.union(*orbit(tuple(map(tuple,item['cells'])))))
    n=0
    for shape in rectangles():
        shapes.remove(shape)
        n+=1
    require(not shapes and n==3*comb(16,12)+6*comb(16,10)+3*comb(16,8)==92118,'family mismatch')
    print('The independent rectangular construction matches all 92,118 translation classes of volume 36.')

if __name__=='__main__':
    main()
