"""Optional SVG figure for the report. Requires matplotlib."""
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
import numpy as np
from sensitivity import results
from scoring import HERE
matplotlib.rcParams.update({'font.size':11,'font.family':'DejaVu Sans','svg.fonttype':'none',
                             'axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,
                             'axes.edgecolor':'#87949d','text.color':'#122636','axes.labelcolor':'#122636',
                             'xtick.color':'#425260','ytick.color':'#425260'})
data=results('scan')
p=np.array([float(i['period_d']) for i in data])
pts=results('periods')
fig,axes=plt.subplots(2,1,figsize=(7.1,4.7),sharex=True)
fig.subplots_adjust(top=.873,bottom=.15,left=.103,right=.978,hspace=.61)
for i,(k,title) in enumerate([('rms_s','Ошибка прогноза главных затмений, с'),('rv_rms_kms','Разброс остатков лучевых скоростей, км/с')]):
 ax=axes[i]
 y=np.array([float(b[k]) for b in data])
 sel=(p>298)&(p<802)
 ax.plot(p[sel],y[sel],color='#273e53',lw=1.5)
 ax.set_xlim(300,800)
 ax.set_title(title,loc='left',fontweight='medium',pad=13,fontsize=12)
 ax.tick_params(axis='y',length=0,pad=7)
 ax.grid(axis='y',color='#d9e0e5',lw=.72)
 ax.set_axisbelow(True)
 if i==0:
  ax.set_yscale('log')
  ax.set_ylim(20,1230)
  ax.set_yticks([30,100,300,1000],['30','100','300','1000'])
  ax.tick_params(axis='both',which='minor',left=False)
 else:
  ax.set_ylim(3.5,15)
  ax.set_yticks([5,8,11,14])
  ax.set_xlabel('Пробный период, сутки',labelpad=7)
 for m,color in [(1,'#005d94'),(2,'#ac491c')]:
  freq=float(pts[m]['period_d'])
  ref=float(pts[m][k])
  ax.axvline(freq,color=color,alpha=.72,dashes=(2,3),lw=1)
  ax.plot(freq,ref,'o',color=color,ms=6.5,mec='white',mew=1,zorder=4)
  offset=[[(12,-8),(14,6)],[(12,0),(14,-19)]][i][m-1]
  ax.annotate(('378,29' if m==1 else '681,2'),(freq,ref),xytext=offset,
              textcoords='offset points',color=color,weight='medium',fontsize=11,
              bbox=dict(facecolor='white',edgecolor='none',pad=1.4,alpha=.95))
fig.savefig(HERE/'results/periods.svg')
plt.close(fig)
