"""Check vertex links, count faces by flood fill, and audit the orbit census."""
import argparse
import itertools as it
import json
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
AXES = ((1,0,0),(0,1,0),(0,0,1))
DIRS = AXES + ((-1,0,0),(0,-1,0),(0,0,-1))


def add(p, q):
    return (p[0]+q[0], p[1]+q[1], p[2]+q[2])


def require(test, message):
    if not test:
        raise ValueError(message)


def component(seed, graph):
    reached, fringe = {seed}, [seed]
    while fringe:
        for v in graph(fringe.pop()):
            if v not in reached:
                reached.add(v)
                fringe.append(v)
    return reached


def check(shape):
    cells = set(shape)
    require(len(cells)==len(shape), 'duplicate cube')
    def adjacent(p):
        return (q for u in DIRS if (q := add(p,u)) in cells)
    require(component(min(cells), adjacent)==cells, 'disconnected solid')

    patches = defaultdict(set)
    links = defaultdict(lambda: defaultdict(set))
    edges = defaultdict(list)
    for p in cells:
        for d,u in enumerate(DIRS):
            if add(p,u) in cells:
                continue
            i = d%3
            q = add(p,u) if d<3 else p
            patches[d,q[i]].add(p)
            a,b = AXES[(i+1)%3], AXES[(i+2)%3]
            cycle = [q,add(q,a),add(add(q,a),b),add(q,b)]
            for k,x in enumerate(cycle):
                y,z = cycle[k-1],cycle[(k+1)%4]
                links[x][y].add(z)
                links[x][z].add(y)
                edges[tuple(sorted([x,y]))].append((p,d))

    faces = Counter()
    for plane in patches.values():
        def neighbors(p):
            return (q for u in DIRS if (q := add(p,u)) in plane)
        while plane:
            patch = component(min(plane),neighbors)
            faces[len(patch)] += 1
            plane.difference_update(patch)
    require(faces=={1:48,2:48}, f'bad faces {faces}')
    for link in links.values():
        require(all(len(a)==2 for a in link.values()), 'bad link degree')
        require(component(min(link),link.get)==set(link), 'disconnected link')
    surface = defaultdict(set)
    for pair in edges.values():
        require(len(pair)==2, 'bad edge')
        a,b = pair
        surface[a].add(b)
        surface[b].add(a)
    require(component(min(surface),surface.get)==set(surface), 'multiple boundary components')
    chi = len(links) - len(edges) + len(surface)
    return chi


def normalize(points):
    points = list(points)
    a,b,c = map(min,zip(*points))
    return tuple(sorted((x-a,y-b,z-c) for x,y,z in points))


def orbit(shape):
    right,left = set(),set()
    for perm in it.permutations(range(3)):
        inversions = sum(a>b for a,b in it.combinations(perm,2))
        i,j,k = perm
        for a,b,c in it.product((-1,1),repeat=3):
            image = normalize((a*p[i],b*p[j],c*p[k]) for p in shape)
            (right if a*b*c*(-1)**inversions==1 else left).add(image)
    return right,left


def read_runs(paths):
    histogram = Counter()
    matches = set()
    partitions = {}
    for name in paths:
        summary = None
        total = 0
        with open(name) as f:
            for line in f:
                tag,*fields = line.split()
                require(summary is None,'trailing data')
                if tag=='match':
                    n,v = map(int,fields[:2])
                    cells = normalize(tuple(map(int,p.split(','))) for p in fields[2:])
                    require(n==48 and v==len(cells), 'unexpected match')
                    require(cells not in matches,'duplicate translation class')
                    matches.add(cells)
                    total += 1
                elif tag=='area':
                    a,count = map(int,fields)
                    histogram[a] += count
                else:
                    require(tag=='summary','bad line')
                    summary = tuple(map(int,fields))
        require(summary is not None,'unfinished search')
        area,index,parts,cut,nodes,hits = summary
        require(area==144 and hits==total and index not in partitions,'bad summary')
        partitions[index] = (parts,cut)
    require(set(partitions)==set(range(parts)) and len(set(partitions.values()))==1,
            'missing or inconsistent partitions')
    return matches,histogram


def audit(shapes, expanded):
    records=[]
    seen=set()
    stats=defaultdict(Counter)
    for s in sorted(shapes):
        if s in seen:
            continue
        right,left = orbit(s)
        all_images=right|left
        require(min(all_images)==s, 'noncanonical representative')
        if expanded:
            require(all_images<=shapes, 'incomplete orbit')
        else:
            require(len(all_images & shapes)==1, 'duplicate representative')
        seen.update(all_images)
        chi=check(s)
        stats[len(s)].update(fixed=len(all_images), free=1, rotations=1+(right!=left),
                             chiral_pairs=int(right!=left))
        records.append(dict(cells=s, fixed=len(all_images), chiral=right!=left, chi=chi))
    for volume in sorted(stats):
        print(volume,dict(stats[volume]))
    print('Boundary Euler characteristics by full isometry class:',dict(Counter(r['chi'] for r in records)))
    return records


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('logs',nargs='*')
    p.add_argument('--write', action='store_true', help='regenerate the data from complete search logs')
    args=p.parse_args()
    path=ROOT/'data'/'minima.jsonl'
    hist=ROOT/'data'/'census.csv'
    if args.logs:
        shapes,counts=read_runs(args.logs)
        print('All candidates:',sum(counts.values()),'balanced:',len(shapes))
        table='area,translation_classes\n'+''.join(f'{a},{counts[a]}\n' for a in range(6,145,2))
        if args.write:
            hist.write_text(table)
        else:
            require(hist.read_text()==table,'histogram mismatch')
    else:
        require(not args.write,'supply search logs to regenerate')
        shapes={tuple(map(tuple,json.loads(row)['cells'])) for row in path.read_text().splitlines()}
    results=audit(shapes,bool(args.logs))
    data=''.join(json.dumps(r,separators=(',',':'))+'\n' for r in results)
    if args.write:
        path.write_text(data)
    else:
        require(path.read_text()==data,'catalogue mismatch')
    print('Verified',len(results),'representatives.')

if __name__=='__main__':
    main()
