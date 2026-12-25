"""Produce the paper figures and three closed triangle meshes at 10 mm per cell."""
import json
import struct
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
import numpy as np
from check import AXES, DIRS, ROOT, add, check, normalize, orbit

OUT = ROOT/'assets'
OUT.mkdir(exist_ok=True)
catalogue = [json.loads(row) for row in (ROOT/'data/minima.jsonl').read_text().splitlines()]
plt.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':12})
ink='#162d42'
colors=[['#1D8192','#285467','#56b6bf'],['#da8041','#ad5328','#ffbd6a']]


def ring():
    s=set()
    for x in (1,4):
        for y in (1,4):
            s.update((x,y,z) for z in range(5))
            s.update((x+k,y,2) for k in (-1,1))
            s.update((x,y+k,2) for k in (-1,1))
    return s


def squares(s):
    for p in sorted(s):
        for j,u in enumerate(DIRS):
            if add(p,u) in s:
                continue
            i=j%3
            q=add(p,u) if j<3 else p
            a,b=AXES[(i+1)%3],AXES[(i+2)%3]
            if j>=3:
                a,b=b,a
            yield p,u,i,[q,add(q,a),add(add(q,a),b),add(q,b)]


def mesh(s):
    facets=[]
    for p,u,i,quad in squares(s):
        for k in (1,2):
            pts=10*np.array([quad[0],quad[k],quad[k+1]])
            facets.append(struct.pack('<12fH',*u,*pts.flat,0))
    assert len(facets)==288
    meta=f'Yusuke Saito | {len(s)} unit cubes | scale 10 mm'.encode().ljust(80)
    (OUT/f'volume-{len(s)}.stl').write_bytes(meta+struct.pack('<I',len(facets))+b''.join(facets))


def render(ax,s):
    # All coordinates increase toward the camera in (x,-y,z).
    view=np.array([.49,-.91,1.6])
    view/=np.linalg.norm(view)
    right=np.cross([0,0,1],view)
    right/=np.linalg.norm(right)
    proj=np.array([right,np.cross(view,right)]).T
    faces=sorted(squares(s),key=lambda f:f[0][0]-f[0][1]+f[0][2])
    for p,u,i,quad in faces:
        if np.dot(u,view)<0:
            continue
        seams=[]
        for a,b in zip(quad,quad[1:]+quad[:1]):
            # Direction from the center of a unit square across this edge.
            v=tuple(np.array(a)+b-2*np.array(p)-np.ones(3,dtype=int)-u)
            seams.append(add(p,v) in s and add(add(p,v),u) not in s)
        assert sum(seams)<2
        verts=np.array(quad)@proj
        color=colors[sum(seams)][i]
        ax.add_patch(Polygon(verts,facecolor=color,edgecolor=color,linewidth=.6,zorder=1))
        for k,seam in enumerate(seams):
            if not seam:
                ax.plot(*verts[[k,(k+1)%4]].T,color=ink,lw=.78,solid_capstyle='round',zorder=1)
    ax.set_aspect('equal')
    ax.autoscale(tight=True)
    ax.margins(.04)
    ax.axis('off')


def save(fig,name):
    for ext in ['png','pdf']:
        fig.savefig(OUT/(name+'.'+ext),dpi=190,bbox_inches='tight',pad_inches=.05,
                    metadata={'Creator':'Yusuke Saito'})
    plt.close(fig)


def main():
    models=[ring()]
    for idx in [62,1]:
        shape=catalogue[idx]['cells']
        a=sorted(range(3),key=lambda i:max(p[i] for p in shape),reverse=True)
        models.append({tuple(p[i] for i in a) for p in shape})
    fig=plt.figure(figsize=(11,3.65))
    for j,s in enumerate(models):
        assert check(s)==0
        assert list(map(list,min(set.union(*orbit(s)))))==catalogue[[103,62,1][j]]['cells']
        mesh(s)
        ax=fig.add_axes([j/3+.005,.135,.32,.85])
        render(ax,s)
        fig.text((j+.5)/3,.05,f'{len(s)} cubes',color=ink,weight='bold',size=14,ha='center')
    save(fig,'gallery')
    fig,axes=plt.subplots(1,3,figsize=(9,3.25))
    for ax,z,label in zip(axes,[0,2,4],['Lower two layers','Middle layer','Upper two layers']):
        for x in range(6):
            for y in range(6):
                v=(x,y,z) in models[0]
                hub=v and z==2 and x in (1,4) and y in (1,4)
                ax.add_patch(Rectangle((x,y),1,1,facecolor=('#e4853e' if hub else '#16798a') if v else '#e9eff1',ec='white',lw=1.4))
        ax.set(xlim=(0,6),ylim=(0,6),aspect='equal')
        ax.axis('off')
        ax.set_title(label,color=ink,size=13,pad=9)
    save(fig,'layers')

if __name__=='__main__':
    main()
