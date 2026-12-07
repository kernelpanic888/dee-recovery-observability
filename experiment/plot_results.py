import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,json,pathlib
root=pathlib.Path('outputs/dee-recovery-reader'); d=json.load(open(root/'results.json')); p=d['summary']['profiles']; methods=['full','full_basis','sensors3','sensors7']; labels=['Full state','Full state / 16 modes','3 sensors','7 sensors']; colors=['#73edaa','#a5b8ad','#edca85','#8ebeff']
plt.rcParams.update({'font.size':11,'axes.facecolor':'#0b1c16','figure.facecolor':'#06100d','text.color':'#e0eee6','axes.labelcolor':'#bdd0c2','xtick.color':'#bdd0c2','ytick.color':'#bdd0c2','axes.edgecolor':'#335840','svg.fonttype':'none'})
fig,ax=plt.subplots(figsize=(11,4.6),layout='constrained'); x=np.arange(6)
for i,(k,l,c) in enumerate(zip(methods,labels,colors)):ax.bar(x+(i-1.5)*.19,[p[a][k] for a in p],width=.18,label=l,color=c)
ax.set_yscale('log');ax.set_ylabel('Mean normalized state-trajectory error');ax.set_xticks(x,['Gaussian .55','Gaussian .80','Shifted','Double','Dipole','Oscillatory']);ax.set_ylim(.015,25);ax.grid(axis='y',alpha=.15);ax.set_axisbelow(True);ax.legend(ncols=4,frameon=False,loc='upper left',labelcolor='#e0eee6',fontsize=9);ax.set_title('Held-out prediction by profile · 801 nodes · 8 cases per profile',loc='left',pad=18);fig.savefig(root/'profile-errors.svg');fig.savefig(root/'profile-errors.png',dpi=180);plt.close(fig)
