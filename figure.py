"""Finite RPY force profiles with the reference spacing one."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from independent import solve,displacement,mobility
ink='#16304a';gray='#617284';green='#007669';blue='#205b8e';red='#ab402a'
plt.rcParams.update({'font.size':11,'text.color':ink,'axes.labelcolor':ink,
                     'axes.edgecolor':gray,'xtick.color':gray,'ytick.color':gray})
fig,(a,b)=plt.subplots(1,2,figsize=(10,3.2))
fig.subplots_adjust(left=.08,right=.98,bottom=.22,top=.8,wspace=.33)
n=96
d=1/216
M=mobility(n,d,np.zeros(n-1))
u=np.linalg.solve(M,np.ones(n))
value,x=solve(n,d)
y=displacement(n)@x
y-=u@y/u.sum()
p=np.linalg.solve(M,y)
q=np.abs(p)**2
q/=q.sum()
i=np.arange(1,n+1)
for ax in [a,b]:
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',alpha=.16)
    ax.set(xlim=(-1,98),xticks=[1,24,48,72,96],xlabel='Sphere index')
a.set_title('Towing at unit speed',loc='left',fontweight='bold',pad=12,color=ink)
b.set_title('An optimal infinitesimal stroke',loc='left',fontweight='bold',pad=12,color=ink)
a.plot(i,u,color=blue,lw=2.3)
a.plot(i,u,'o',ms=2.5,color=blue)
a.axhline(u.mean(),color=gray,ls=':',lw=1.5)
a.text(27,u.mean()+.01,'Mean force',color=gray)
a.set(ylabel='Axial force',ylim=(.44,.69),yticks=[.45,.5,.55,.6,.65])
b.bar(i,100*q,width=.82,color=green)
b.set(ylabel='Squared force share (%)',ylim=(0,10.5))
b.text(48,8.3,'First and last four',ha='center',fontsize=10.5)
b.text(48,6.45,'%.1f%% combined'%(100*(sum(q[:4])+sum(q[-4:]))),ha='center',fontweight='bold',color=green)
fig.savefig('profiles.png',dpi=240,bbox_inches='tight',pad_inches=.1)
