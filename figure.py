"""Schematic of a possible allocation in compactified time, with sampled curves."""
import numpy as np
import json
import matplotlib.pyplot as plt
from pathlib import Path

data=json.loads(Path('sample.json').read_text())
z=np.linspace(-1,1,60001)
coef=np.array([complex(a,b) for a,b in data['weight']])
rate=abs(np.polynomial.polynomial.polyval(np.exp(1j*np.pi*(z+.5)),coef))**4
rate/=np.mean(rate[:-1])
mass=np.r_[0,np.cumsum(rate[:-1]+rate[1:])]
mass/=mass[-1]
m=18
edges=(np.arange(2*m)+.5)/(2*m)
times=np.interp(edges,mass,z)
ink='#143452'
teal='#007467'
blue='#507eb2'
orange='#b74518'
fig=plt.figure(figsize=(11.7,5.9),facecolor='white')
fig.text(.065,.91,'Sharing observation times between two fermions',color=ink,weight='bold',size=20)
fig.text(.065,.843,'The rotated trial density shifts observations toward two regions. Each row shows 18 illustrative windows.',color=ink,size=12)
l=fig.add_axes([.163,.44,.764,.296])
r=fig.add_axes([.163,.205,.764,.157])
for ax in (l,r):
    for s in ax.spines.values():s.set_visible(False)
    ax.tick_params(length=0,labelcolor=ink,pad=6)
    ax.set_facecolor('#f0f4f8')
    ax.set_xlim(-1,1)
    ax.set_xticks(np.arange(-1,1.01,.25))
l.set_xticklabels([])
l.grid(color='white',lw=1.3)
l.plot(z,rate,color=teal,lw=2.7,label='Two-mode trial')
l.axhline(1,color=blue,ls='--',lw=2,label='Uniform angle')
l.set_ylim(0,max(rate)*1.12)
l.set_ylabel('Relative density',color=ink,labelpad=8)
l.legend(loc='upper center',ncol=1,frameon=False,fontsize=10)
for y,x,c in [(1,2*edges-1,blue),(0,times,teal)]:
    for a,b in zip(x[::2],x[1::2]):
        r.fill_between([a,b],[y-.3]*2,[y+.3]*2,color=c,lw=0)
r.set_yticks([1,0],['Uniform angle','Two-mode trial'])
r.set_ylim(-.55,1.55)
r.set_xlabel(r'Compactified time   $2\arctan(t)/\pi$',color=ink,labelpad=7)
fig.text(.065,.04,'The density is an input to the limit of many windows. No claim of optimality at 18 windows is made.',size=10.4,color=ink)
fig.savefig('windows.png',dpi=170)
