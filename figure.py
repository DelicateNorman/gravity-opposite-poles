"""Meridional sections of (2) at common scale."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from examples import params, free
fig,ax=plt.subplots(figsize=(6.1,1.65))
ax.set_position([0,0,1,1])
for P,c,label in [(1.5,.59,'Cylindrical belt'),(5/3,1.95,'Belt disappears'),(4.15,3.75,'Flat end faces')]:
    x,H,L=params(P)
    z=x*np.linspace(0,1,200)**3
    R=np.sqrt([max(0,L**(-2/3)-1)]+[free(t,L) for t in z[1:]])
    r=np.r_[R,R[::-1]]
    h=np.r_[z,1-z[::-1]]
    ax.fill_betweenx(h,c-r,c+r,color='#d9ece9',ec='#056457',lw=1.1)
    ax.plot([c,c],[-.05,1.05],lw=.6,color='#55758a',dashes=(3,2))
    ax.plot([c,c],[0,1],'o',color='#b45128',ms=3)
    if x<.5:
        for d in [-1,1]:
            ax.plot([c+d*np.sqrt(H)]*2,[x,1-x],lw=2.2,color='#162f4c')
    ax.text(c,-.12,label,fontsize=9,ha='center',va='top',color='#162f4c')
ax.set_xlim(0,4.95);ax.set_ylim(-.28,1.06)
ax.set_aspect('equal')
ax.axis('off')
fig.savefig('profiles.pdf',metadata={'CreationDate':None,'ModDate':None})
