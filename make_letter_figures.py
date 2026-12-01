"""Create two compact, caption-free Letter figures from MATLAB results."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.io import loadmat

root = Path(__file__).resolve().parent
out = root / 'case_results' / 'letter_figures'
out.mkdir(exist_ok=True)
d = loadmat(root / 'case_results/results.mat', squeeze_me=True)
m = json.loads((root / 'case_results/metrics.json').read_text())
t = d['t']
plt.rcParams.update({'font.family':'Times New Roman', 'mathtext.fontset':'stix',
    'font.size':8, 'axes.labelsize':8, 'legend.fontsize':7,
    'xtick.labelsize':7, 'ytick.labelsize':7,
    'axes.linewidth':.65, 'lines.linewidth':1.05,
    'axes.spines.top':False, 'axes.spines.right':False,
    'savefig.facecolor':'white', 'pdf.fonttype':42, 'ps.fonttype':42})
blue='#0072B2'; red='#D55E00'

def style(ax, tag):
    ax.grid(alpha=.18, linewidth=.45)
    ax.tick_params(direction='out', length=3, width=.6)
    ax.text(.98,.04,tag, transform=ax.transAxes, ha='right', va='bottom', fontsize=8)

def save(fig, name):
    # Sized for an approximately 89-mm-wide single column in Word.
    for ext in ('png','tiff','pdf','svg'):
        target = out / f'{name}.{ext}'
        fig.savefig(target, dpi=1200)
        if ext == 'svg':
            target.write_text('\n'.join(line.rstrip() for line in target.read_text(encoding='utf-8').splitlines())+'\n', encoding='utf-8')
    plt.close(fig)

fig, ax = plt.subplots(2,1,figsize=(3.5,2.65),sharex=True,layout='constrained')
fig.get_layout_engine().set(hspace=.025, h_pad=.015)
ax[0].plot(t,d['zRef'].real,'k-',label='Modal equation')
ax[0].plot(t,d['z'].real,color=red,ls='--',label='History pairing')
ax[0].plot(t,d['naive'].real,color=blue,ls=':',label='Boundary only')
ax[0].set(xlim=(0,10),ylabel=r'$\mathrm{Re}\{z_k(t)\}$')
ax[0].legend(loc='upper right',frameon=False,handlelength=2,fontsize=6.5,labelspacing=.2)
ax[0].set_ylim(-.026,.040)
ax[0].ticklabel_format(axis='y',style='sci',scilimits=(0,0),useMathText=True)
ax[1].plot(t,d['Y'][2],color='k',label='Simulation results')
ax[1].plot(t,d['Yhat'][2],color=red,ls='--',label='Selected pair')
ax[1].set(xlim=(0,10),xlabel='Time (s)',ylabel='Tie-line power (pu)')
ax[1].legend(loc='upper right',frameon=False)
ax[1].ticklabel_format(axis='y',style='sci',scilimits=(0,0),useMathText=True)
for a,tag in zip(ax,['(a)','(b)']): style(a,tag)
# First positive peak: retain the genuine overlap of modal ODE and pairing.
peak_mask=(t>=0)&(t<=1.2)
peak_time=t[peak_mask][np.argmax(d['zRef'].real[peak_mask])]
zoom=(t>=peak_time-.09)&(t<=peak_time+.09)
ins=ax[0].inset_axes([.16,.66,.33,.32])
ins.plot(t,d['zRef'].real,'k-',lw=.8)
ins.plot(t,d['z'].real,color=red,ls='--',lw=.8)
ins.plot(t,d['naive'].real,color=blue,ls=':',lw=.9)
vals=np.concatenate([d['zRef'].real[zoom],d['naive'].real[zoom]])
span=vals.max()-vals.min()
ins.set(xlim=(peak_time-.09,peak_time+.09),
        ylim=(vals.min()-.15*span,vals.max()+.15*span))
ins.tick_params(labelsize=5,length=2,pad=1)
ins.locator_params(axis='both',nbins=3)
ins.ticklabel_format(axis='y',style='plain',useOffset=False)
ins.grid(alpha=.2,lw=.4)
for sp in ins.spines.values(): sp.set_visible(True); sp.set_linewidth(.5)
_, connectors=ax[0].indicate_inset_zoom(ins,edgecolor='.45',linewidth=.55,alpha=.65)
for connector in connectors:
    connector.set_visible(False)
save(fig,'fig1_modal_projection_reconstruction')

# Compare predictions and independently simulated quantities on the same
# dimensionless scale. Normalize each pair of channels to channel 2.
control=np.array(m['controllability']); peaks=np.array(m['inputPeak'])
observe=np.array(m['observability'][:2])
lam=complex(*m['lambda']); basis=np.array([np.exp(lam*t).real,np.exp(lam*t).imag])
coeff=np.linalg.lstsq(basis.T,d['Ym'][:2].T,rcond=None)[0].T
amplitudes=np.linalg.norm(coeff,axis=1)
predictions=[control/control[1], observe/observe[1]]
simulations=[peaks/peaks[1], amplitudes/amplitudes[1]]
fig,ax=plt.subplots(figsize=(3.5,1.85),layout='constrained')
x=np.array([0,1,2.35,3.35]); width=.30
ax.bar(x-width/2,np.concatenate(predictions),width,color='white',edgecolor=blue,
       linewidth=.9,label='Modal coefficient')
ax.bar(x+width/2,np.concatenate(simulations),width,color=red,alpha=.8,
       edgecolor='black',linewidth=.4,label='Simulation results')
ax.axvline(1.675,ymax=.85,color='.45',ls='--',lw=.7)
ax.set(xticks=x,xticklabels=['Area 1 input','Area 2 input','Area 1 speed','Area 2 speed'],
       ylim=(0,1.85),ylabel='Ratio to channel 2')
ax.legend(loc='upper center',ncol=2,frameon=False,handlelength=1.5,
          columnspacing=.8,fontsize=6.5)
ax.set_axisbelow(True)
ax.grid(axis='y',alpha=.18,linewidth=.45)
ax.tick_params(direction='out',length=3,width=.6)
ax.tick_params(axis='x',labelsize=7)
save(fig,'fig2_channel_coupling_validation')
print(out)
