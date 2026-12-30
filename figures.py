"""Run after audit.py. Recreates the three vector figures and visual summary."""
import csv
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.ticker import ScalarFormatter
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'font.size':10,'axes.labelcolor':'#143553','text.color':'#143553','axes.edgecolor':'#7893a0','pdf.fonttype':42})
blue,green,red='#153954','#00766b','#b44421'
def get(s):return list(csv.DictReader(open(s+'.csv')))
a,b,s=get('audit'),get('intervals'),get('simulation')
def col(data,k):return np.array([float(t[k]) for t in data])
def finish(f,key):
    f.tight_layout(pad=1.1);f.savefig(key+'.pdf');plt.close(f)
def bars(ax):
    for j,r in enumerate(b[:6]):
        x,y=float(r['low']),float(r['high'])
        ink=green if j<4 else red
        ax.plot([x,y],[j,j],lw=5,color=ink,alpha=.55,solid_capstyle='round')
        ax.scatter(float(a[j]['ratio']),j,c=ink,zorder=3,s=38)
    ax.axvspan(90.58,109.69,color=green,alpha=.09)
    ax.set_yticks(range(6),[x['nm']+' nm' for x in b[:6]])
    ax.set_xscale('log');ax.set_xticks([90,120,160,220,300,400],['90','120','160','220','300','400']);ax.minorticks_off()
    ax.set_ylim(5.6,-.6);ax.set_xlabel('Exposure count / listed count  (log scale)')
def ranks(ax):
    for i,(u,v) in enumerate([(1,4),(4,1)]):
        y=[float(a[u]['yield_count_pct'])/float(a[v]['yield_count_pct']),float(a[u]['yield_dose_pct'])/float(a[v]['yield_dose_pct'])]
        if not i:
            ax.axhline(1,color=blue,ls='--',lw=1);ax.plot([0,1],y,'o-',color=blue,lw=2,ms=8)
            for j,p in enumerate(y):ax.text(j,p+.03,f'{p:.3f}',ha='center',weight='bold')
    ax.set(xlim=(-.28,1.28),ylim=(.68,1.28),ylabel='Yield at 420 nm / yield at 660 nm')
    ax.set_xticks([0,1],['Listed counts','Stated exposure'])
    ax.text(.02,1.2,'420 nm leads',color=green,transform=ax.get_yaxis_transform())
    ax.text(.98,.76,'660 nm leads',color=red,ha='right',transform=ax.get_yaxis_transform())
f,axes=plt.subplots(1,2,figsize=(9,3.7))
bars(axes[0]);ranks(axes[1])
for ax,t in zip(axes,['a   Shared scale test','b   Wavelength choice']):ax.set_title(t,loc='left',weight='bold')
finish(f,'dose')
f,axes=plt.subplots(1,2,figsize=(9,3.7))
x=col(s[:6],'factor');y=col(s[:6],'frequency')
axes[0].plot(x,col(s[:6],'theory')*100,color=blue,label='Quadrature')
axes[0].scatter(x,y*100,color=green,label='Simulation',zorder=3)
axes[0].set(xlabel='Factor applied to one row',ylabel='Flagged trials (%)',ylim=(-2,105))
axes[0].legend(frameon=False,loc='lower right')
for j,r in enumerate(s):
    l,m,u=[float(r[k]) for k in ['F025','median','F975']]
    axes[1].plot([l,u],[j,j],lw=4,color=green if j<6 else red,alpha=.6)
    axes[1].plot(m,j,'o',color=blue)
axes[1].axvline(np.exp(.289213513/2),color=red,ls='--')
axes[1].set_yticks(range(7),[v['factor'] for v in s]);axes[1].invert_yaxis();axes[1].set_xlabel('Minimum residual factor')
for ax,t in zip(axes,['a   Six-row detection probability','b   Median and central 95%']):ax.set_title(t,loc='left',weight='bold')
finish(f,'power')
f,axes=plt.subplots(1,2,figsize=(9,3.6))
for ax,data,title in zip(axes,[a[6:11],a[12:17]],['a   Hydrogen  •  T. Li et al.','b   Peroxide  •  J. Li et al.']):
    ax.set_title(title,loc='left',weight='bold');ax.axhline(1,color=blue,ls='--',lw=1)
    for k,label,ink,marker in [('ratio','Direct photon count',green,'o'),('yield_implied_ratio','Yield-implied count',red,'x')]:
        z=[r for r in data if r[k]];ax.scatter(col(z,'nm'),col(z,k),c=ink,label=label,marker=marker,s=55,zorder=3)
    ax.set(xlabel='Wavelength (nm)',ylabel='Exposure count / comparison count');ax.set_xticks(col(data,'nm'))
axes[0].set_ylim(.78,1.29);axes[1].set_ylim(.7,3.45)
f.legend(*axes[0].get_legend_handles_labels(),loc='lower center',ncol=2,frameon=False)
f.tight_layout(rect=(0,.1,1,1));f.savefig('external.pdf');plt.close(f)
f,axes=plt.subplots(1,2,figsize=(12.8,5.1),gridspec_kw={'width_ratios':[1.2,1]})
bars(axes[0]);ranks(axes[1])
f.subplots_adjust(left=.09,right=.97,top=.76,bottom=.23,wspace=.32)
f.text(.03,.90,'Photon counts can change which wavelength appears more efficient',fontsize=20,weight='bold')
f.text(.03,.82,'Peroxide production in carbon dots    /    Six wavelengths    /    Independent bounds on optical inputs',fontsize=13,color=green)
f.text(.03,.055,'Four rows admit a common scale. The 660 and 1200 nm intervals are separate. Matched optical measurements are needed.',fontsize=12)
f.savefig('Graphical_Abstract.pdf');plt.close(f)
pairs=get('pairs');choices=get('choices')
f,axes=plt.subplots(1,2,figsize=(9,3.8))
for k,(ax,tag) in enumerate(zip(axes,['Photons per product','Radiant energy per product'])):
    group=[v for v in pairs if v['study']=='Meng' and v['nm1']=='590' and int(v['alpha'])==k and float(v['slope'])<1.51]
    for j,v in enumerate(group):
        l,u=float(v['lower_cost_ratio']),float(v['upper_cost_ratio'])
        ink=green if u<1 else red
        ax.plot([l,u],[j,j],lw=4,color=ink,solid_capstyle='round')
        ax.plot([l,u],[j,j],'o',color=ink,ms=4)
        ax.text(u+.025,j,format(u,'.3f'),va='center',fontsize=9)
    ax.axvline(1,color=blue,ls='--',lw=1)
    ax.set_yticks(range(5),[v['nm2']+' nm' for v in group])
    ax.set_ylim(4.6,-.6); ax.set_xlim(0,1.32)
    ax.set_title(('a   ' if k==0 else 'b   ')+tag,loc='left',weight='bold')
    ax.set_xlabel('Cost at 590 nm / cost at comparator')
finish(f,'decision')
