"""RF impedance analysis and ideal L-network synthesis. Run python smith.py."""
import argparse
import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import TextBox, RadioButtons, Button


def gamma(z):
    return (z - 1) / (z + 1)


def metrics(zl, z0):
    if not np.isfinite([zl.real, zl.imag, z0]).all() or z0 <= 0 or zl.real < 0:
        raise ValueError('Require finite passive load and positive reference impedance')
    g = gamma(zl / z0)
    m = abs(g)
    return g, np.inf if m >= 1 else (1+m)/(1-m), np.inf if m == 0 else -20*np.log10(m)


def match(zl, z0):
    metrics(zl, z0)
    r, x = zl.real, zl.imag
    if 0 < r <= z0:
        q = np.sqrt(r*(z0-r))
        return [('series_then_shunt', s-x, s/(r*z0)) for s in ([q,-q] if q else [0])]
    if r > z0:
        y = 1/zl; g,b = y.real,y.imag
        q = np.sqrt(max(0,g/z0-g*g))
        return [('shunt_then_series', s/(g*g+s*s), s-b) for s in ([q,-q] if q else [0])]
    return []


def components(solution, f):
    _, x, b = solution; w = 2*np.pi*f
    series = ('L',x/w) if x>0 else ('C',-1/(w*x)) if x<0 else ('wire',0)
    shunt = ('C',b/w) if b>0 else ('L',-1/(w*b)) if b<0 else ('open',0)
    return series, shunt


def component_label(c):
    kind,v=c
    return f'{v*1e9:.2f} nH' if kind=='L' else f'{v*1e12:.2f} pF' if kind=='C' else kind


def sweep(zl,z0,f,solution,frequencies):
    """Fixed complex load approximation; actual L/C values held fixed."""
    order,x,b=solution; ratio=np.asarray(frequencies)/f
    xs=x*ratio if x>=0 else x/ratio
    bs=b*ratio if b>=0 else b/ratio
    with np.errstate(divide='ignore',invalid='ignore'):
        if order=='series_then_shunt':
            z=zl+1j*xs
            # Compute reflection directly from admittance numerator/denominator.
            a=1+1j*bs*z
            return (z-z0*a)/(z+z0*a)
        a=1+1j*bs*zl
        n=zl+1j*xs*a
        return (n-z0*a)/(n+z0*a)


def trajectory(zl,z0,solution):
    order,x,b=solution; t=np.linspace(0,1,160)
    if order=='series_then_shunt':
        z=zl+1j*x*t; a=z[-1]; y=1/a+1j*b*t
        return gamma(z/z0), (1-z0*y)/(1+z0*y)
    y=1/zl+1j*b*t; z=1/y[-1]+1j*x*t
    return (1-z0*y)/(1+z0*y),gamma(z/z0)


BG='#101b2d'; PANEL='#17263c'; GRID='#39516b'; TEXT='#d8e6f5'; CYAN='#42d9e8'; GOLD='#ffbd69'

def draw(ax):
    ax.clear(); ax.set_facecolor(PANEL)
    t=np.linspace(0,2*np.pi,600); ax.plot(np.cos(t),np.sin(t),color=TEXT,lw=1.2)
    for r in [.2,.5,1,2,5]:
        g=gamma(r+1j*np.linspace(-200,200,8000)); ax.plot(g.real,g.imag,color=GRID,lw=.8)
        ax.text((r-1)/(r+1),.025,str(r),color=TEXT,fontsize=7,ha='center')
    for x in [.2,.5,1,2,5,-.2,-.5,-1,-2,-5]:
        g=gamma(np.linspace(0,200,5000)+1j*x); ax.plot(g.real,g.imag,color=GRID,lw=.8)
    ax.axhline(0,color=GRID,lw=.8); ax.set(aspect='equal',xlim=(-1.08,1.08),ylim=(-1.08,1.08),xlabel='Re Γ',ylabel='Im Γ')
    ax.set_title('01 / IMPEDANCE & MATCHING PATH',loc='left',color=TEXT,fontsize=11,pad=12)


def export_csv(path, freqs, g):
    with open(path,'w',newline='') as file:
        w=csv.writer(file); w.writerow(['frequency_hz','gamma_real','gamma_imag','return_loss_db','vswr'])
        for f,v in zip(freqs,g):
            m=abs(v); w.writerow([f,v.real,v.imag,-20*np.log10(max(m,1e-15)),(1+m)/(1-m) if m<1 else np.inf])


def dashboard(zl=25+30j,z0=50,f=100e6,output=None):
    plt.rcParams.update({'text.color':TEXT,'axes.labelcolor':TEXT,'xtick.color':TEXT,'ytick.color':TEXT,'axes.edgecolor':GRID,'font.size':10})
    fig=plt.figure(figsize=(14,8),facecolor=BG)
    fig.text(.055,.95,'SMITH LAB  /  RF IMPEDANCE ANALYZER',fontsize=22,weight='bold',color=TEXT)
    fig.text(.057,.915,'Complex impedance  •  L-network synthesis  •  Frequency response',color=CYAN,fontsize=11)
    ax=fig.add_axes([.06,.28,.48,.58]); resp=fig.add_axes([.60,.42,.35,.43]); info=fig.text(.60,.36,'',va='top',fontsize=10,linespacing=1.45)
    boxes=[]
    for i,(label,value) in enumerate([('Load (Ω)',str(zl)),('Reference (Ω)',str(z0)),('Frequency (MHz)',str(f/1e6))]):
        left=.06+i*.18; fig.text(left,.195,label,color=TEXT,fontsize=9)
        box=TextBox(fig.add_axes([left,.135,.16,.045]),'',initial=value,color=PANEL,hovercolor=GRID); box.text_disp.set_color(TEXT); boxes.append(box)
    radio=RadioButtons(fig.add_axes([.06,.035,.27,.075],facecolor=PANEL),['Solution A','Solution B'],activecolor=CYAN)
    for l in radio.labels:l.set_color(TEXT)
    button=Button(fig.add_axes([.36,.045,.20,.055]),'Export sweep CSV',color=PANEL,hovercolor=GRID); button.label.set_color(TEXT)
    state={}; status=fig.text(.60,.055,'Press Enter to update inputs.',color=CYAN,fontsize=9)
    def update(_=None):
        try:
            load=complex(boxes[0].text.replace(' ','').replace('i','j')); ref=float(boxes[1].text); freq=float(boxes[2].text)*1e6
            if not np.isfinite(freq) or freq<=0: raise ValueError('Frequency must be finite and positive')
            g,v,rl=metrics(load,ref); sols=match(load,ref); draw(ax)
            t=np.linspace(0,2*np.pi,400); ax.plot(abs(g)*np.cos(t),abs(g)*np.sin(t),'--',color=GOLD,lw=1,label='Constant VSWR')
            ax.scatter([g.real,0],[g.imag,0],c=[GOLD,CYAN],s=[65,45],zorder=5)
            ax.annotate('Load',(g.real,g.imag),xytext=(8,9),textcoords='offset points',color=GOLD)
            ax.annotate('Match',(0,0),xytext=(8,-15),textcoords='offset points',color=CYAN)
            resp.clear(); resp.set_facecolor(PANEL); resp.set_title('02 / RETURN LOSS VS FREQUENCY',loc='left',color=TEXT,fontsize=11,pad=12)
            freqs=np.linspace(.5*freq,1.5*freq,501); response=np.full(freqs.shape,g,dtype=complex)
            details='No ideal L-match for zero resistance.'
            if sols:
                sol=sols[min(int(radio.value_selected.endswith('B')),len(sols)-1)]; a,b=trajectory(load,ref,sol)
                ax.plot(a.real,a.imag,color=CYAN,lw=2.6,label='First element'); ax.plot(b.real,b.imag,color='#a99cff',lw=2.6,label='Second element')
                response=sweep(load,ref,freq,sol,freqs); c,d=components(sol,freq)
                details=f"Load → {'series → shunt' if sol[0]=='series_then_shunt' else 'shunt → series'} → source\nSeries: {component_label(c)}     Shunt: {component_label(d)}"
                if len(sols)==1: details+='\nOne distinct solution'
            ax.legend(loc='lower left',fontsize=8,facecolor=PANEL,labelcolor=TEXT)
            loss=np.minimum(60,-20*np.log10(np.maximum(abs(response),1e-15)))
            resp.plot(freqs/1e6,loss,color=CYAN,lw=2.2); resp.axhline(10,color=GOLD,ls='--',lw=1,label='10 dB target'); resp.axvline(freq/1e6,color=GRID,ls=':'); resp.grid(alpha=.2); resp.set(xlabel='Frequency (MHz)',ylabel='Return loss (dB, capped at 60)',ylim=(0,65)); resp.legend(facecolor=PANEL,labelcolor=TEXT,fontsize=8)
            info.set_text(f'03 / LOAD DIAGNOSTICS\nΓ = {g.real:+.3f} {g.imag:+.3f}j    |Γ| = {abs(g):.3f}\nVSWR = {v:.3f}     Return loss = {rl:.2f} dB\nReflected power = {abs(g)**2*100:.2f}%\n\n04 / IDEAL MATCHING NETWORK\n{details}')
            state.update(freqs=freqs,response=response); status.set_text('Ideal components • constant complex load model'); fig.canvas.draw_idle()
        except (ValueError,OverflowError) as e:
            state.clear(); status.set_text(f'Input error: {e}'); fig.canvas.draw_idle()
    def save(_):
        if state:
            path=Path('smith_sweep.csv'); export_csv(path,state['freqs'],state['response']); status.set_text(f'Exported {path}'); fig.canvas.draw_idle()
    for box in boxes: box.on_submit(update)
    radio.on_clicked(update); button.on_clicked(save); update()
    if output: fig.savefig(output,dpi=150,facecolor=BG); plt.close(fig)
    else: plt.show()


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--load',default='25+30j'); p.add_argument('--z0',type=float,default=50); p.add_argument('--mhz',type=float,default=100); p.add_argument('--output',help='Save dashboard PNG instead of opening GUI'); a=p.parse_args(); dashboard(complex(a.load),a.z0,a.mhz*1e6,a.output)

if __name__=='__main__':main()
