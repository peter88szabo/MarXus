"""Plot calculated Gamma channels from the offline Workbench tables.

Usage: python plot_products.py [--root WORKBENCH_DIR] [--output DIRECTORY].
Choose the workbench directory containing results/ and references/.
The default output is a 7 × 5 inch, 600 dpi PNG beside each set of solver
tables. Requires matplotlib.
The optional sensitivity overlays use only available MESS tables.
"""
from pathlib import Path
import argparse
import csv
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, FuncFormatter

INK = '#173454'
MUTED = '#48647c'
BLUE = '#1261ad'
RUST = '#bd5013'
# A pair of panels fits the Workbench's double-column page. All text and
# line sizes below are in print points (72 per inch), independent of dpi.
PAGE = (7, 5)
DPI = 600
PAIRS = (('P5', BLUE, 'IEPOX + OH'), ('P7', RUST, 'hemiacetal + HO₂'))
PRESSURES = ((500, '#5e55a1'), (600, '#147a92'), (760, '#bc4d1f'))
THEME = {'font.family':'DejaVu Sans','font.size':8,'axes.spines.right':False,
         'axes.spines.top':False, 'text.color':INK, 'axes.labelcolor':INK,
         'xtick.color':MUTED, 'ytick.color':MUTED, 'axes.edgecolor':'#9eb4c4',
         'axes.titleweight':'bold','axes.titlecolor':INK, 'axes.titlelocation':'left',
         'axes.labelpad':3, 'figure.facecolor':'white', 'savefig.facecolor':'white',
         'mathtext.fontset':'dejavusans', 'axes.formatter.useoffset':False}


def yields(path):
    """Select the net, final product table by its title and directed header.

    The output tables already contain percent. Never convert it a second
    time or substitute stabilization, initial branching or net capture.
    """
    text=path.read_text(encoding='utf-8')
    block,=[x for x in text.split('\n\n')
            if '# final steady state: Bimolecular-to-bimolecular yields, overall' in x]
    lines=csv.DictReader(x for x in block.splitlines() if x and not x.startswith('#'))
    data={}
    for row in lines:
        key=float(row['T[K]']),float(row['P[Torr]'])
        assert key not in data
        data[key]={product:float(row['R->'+product]) for product,_,_ in PAIRS}
    return data


def series(data,p,product):
    """Return temperatures and yields at a single computed pressure in Torr."""
    return list(zip(*sorted((t,row[product]) for (t,bath),row in data.items() if bath==p)))


def header(fig,title,subtitle):
    """Use a common hierarchy for standalone figures and report pages."""
    fig.text(.04,.973,title,fontsize=12,fontweight='bold',va='top')
    fig.text(.04,.923,subtitle,fontsize=8.5,color=MUTED,va='top')


def axis(ax,xlabel):
    """Draw unobtrusive major guides and use a zero baseline where useful."""
    ax.grid(which='major',axis='y',color='#dce6ee',lw=.6)
    ax.set_axisbelow(True)
    ax.set_xlabel(xlabel)
    ax.tick_params(length=2.5,pad=3,labelsize=7.5)
    ax.margins(x=.055,y=.13)
    ax.yaxis.set_major_locator(MaxNLocator(4))


def line(ax,x,y,color):
    """The filled markers are computed conditions. Lines only guide the eye."""
    ax.plot(x,y,'o-',markersize=3,lw=1.35,color=color,zorder=3)


def reference(ax,x,y,color,original):
    """Do not connect, interpolate or silently combine the two MESS sources."""
    ax.plot(x,y,marker='o' if original else 's',mfc='none',mec=color,mew=.9,
            ms=6.9 if original else 5.3,ls='none',zorder=4)


def legend(fig,entries,note):
    """Reserve a common footer for the color key, source markers and note."""
    entries=entries+[
        Line2D([],[],color=INK,marker='o',ms=3,lw=1.35,label='MarXus'),
        Line2D([],[],color=INK,marker='o',mfc='none',ms=6.9,ls='',label='Original MESS'),
        Line2D([],[],color=INK,marker='s',mfc='none',ms=5.3,ls='',label='New MESS run')]
    fig.legend(handles=entries,loc='center',bbox_to_anchor=(.5,.075),
               frameon=False,ncol=len(entries),columnspacing=1.05,
               handlelength=1.3,handletextpad=.45,fontsize=7.6)
    fig.text(.5,.022,note,ha='center',color=MUTED,fontsize=7.5)


def panels(rows):
    """Place two cases side by side, with room for six-digit P7 tick labels.

    The space between rows includes the temperature or energy title and
    the next panel's channel name. Keep the entire page when saving so
    differences in tick text cannot change the final physical dimensions.
    """
    fig,axes=plt.subplots(rows,2,figsize=PAGE)
    fig.subplots_adjust(left=.116,right=.973,bottom=.205,top=.81,
                        wspace=.395,hspace=.66)
    return fig,axes


def products(root):
    """Two five-well results at 760 Torr. Set log Y for the trace channel."""
    fig,axes=panels(1)
    header(fig,'P5 and P7 in the two five-well networks',
           'Z,Z-OH-allyl + O₂   ·   760 Torr   ·   Overall yield conditional on net reaction')
    for j,(ax,stem) in enumerate(zip(axes,['zz_case1','zz_case2'])):
        calc=yields(root/'results'/(stem+'_steady_tables.csv'))
        native=yields(root/'references'/(stem+'.csv'))
        scan=yields(root/'references'/'zz_case2_scan.csv') if j else None
        axis(ax,'Temperature (K)')
        ax.set_title(['Case 1  ·  B4P5 at 11.5 kcal/mol', 'Case 2  ·  B4P5 at 12.7 kcal/mol'][j],pad=8,fontsize=9)
        ax.set_ylabel('Overall yield (%)')
        for product,color,_ in PAIRS:
            x,y=series(calc,760,product)
            line(ax,x,y,color)
            if scan: reference(ax,*series(scan,760,product),color,False)
            reference(ax,*series(native,760,product),color,True)
        ax.set_xticks(x)
        if j == 0:
            ax.yaxis.set_major_locator(MaxNLocator(5))
        else:
            ax.set_yscale('log')
            ax.set_ylim(1e-4,10)
            ax.yaxis.set_major_formatter(FuncFormatter(lambda y,pos:f'{y:g}'))
    legend(fig,[Line2D([],[],color=c,lw=2,label=f'{p}  {n}') for p,c,n in PAIRS],
           'Original Case 2 covers only 300 K at 760 Torr. Squares show an independent grid calculation.')
    return fig


def grid(root):
    """Separate products to avoid hiding P7 at any pressure."""
    fig,axes=panels(2)
    header(fig,'Pressure and temperature dependence',
           'Overall yields after return to R has been removed. The vertical scales differ by product.')
    for j,stem in enumerate(['zz_case1','zz_case2']):
        calc=yields(root/'results'/(stem+'_steady_tables.csv'))
        original=yields(root/'references'/(stem+'.csv'))
        scan=yields(root/'references'/'zz_case2_scan.csv') if j else None
        for i,(product,_,caption) in enumerate(PAIRS):
            ax=axes[i,j]
            axis(ax,'Temperature (K)')
            ax.set_title(f'Case {j+1}  ·  {product}   {caption}',fontsize=9,pad=6)
            ax.set_ylabel('Overall yield (%)')
            for p,color in PRESSURES:
                x,y=series(calc,p,product)
                line(ax,x,y,color)
                if scan: reference(ax,*series(scan,p,product),color,False)
                if not j or p==760: reference(ax,*series(original,p,product),color,True)
            ax.set_xticks(x)
    legend(fig,[Line2D([],[],color=c,lw=2,label=f'{p} Torr') for p,c in PRESSURES],
           'B4P5 lies 11.5 kcal/mol above G2 in Case 1 and 12.7 kcal/mol above G2 in Case 2.')
    return fig


def sensitivity(root):
    """Plot the three calculated saddle energies, with fixed Eckart depths."""
    fig,axes=panels(2)
    header(fig,'Sensitivity to the B4P5 saddle',
           '300 K   ·   760 Torr   ·   Only the saddle energy changes. Each panel has its own vertical scale.')
    for j,(stem,center) in enumerate([('zz_case1',11.5),('zz_case2',12.7)]):
        energies=[center+i for i in [-1,0,1]]
        models=[stem+suffix for suffix in ['_low','','_high']]
        data=[yields(root/'results'/(name+'_steady_tables.csv'))[300,760] for name in models]
        for i,(product,color,caption) in enumerate(PAIRS):
            ax=axes[i,j]
            axis(ax,'B4P5 relative to G2 (kcal/mol)')
            ax.set_title(f'Case {j+1}  ·  {product}   {caption}',fontsize=9,pad=6)
            ax.set_ylabel('Overall yield (%)')
            y=[row[product] for row in data]
            line(ax,energies,y,color)
            for x,name in zip(energies,models):
                ref=root/'references'/(name+'.csv')
                if ref.exists(): reference(ax,[x],[yields(ref)[300,760][product]],color,not j or name==stem)
            if j: reference(ax,[center],[yields(root/'references'/'zz_case2_scan.csv')[300,760][product]],color,False)
            ax.set_xticks(energies)
    legend(fig,[],'The two off-center G13 calculations are new perturbations. All scans retain the supplied Eckart depths.')
    return fig


def main():
    """Write fixed-size PNG files next to their data unless given an output directory."""
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parent.parent)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    output=args.output or args.root/'results'
    output.mkdir(exist_ok=True,parents=True)
    with plt.rc_context(THEME):
        for name,generate in [('P5-P7',products),('P5-P7-pressure',grid),('B4P5-scan',sensitivity)]:
            fig=generate(args.root)
            fig.savefig(output/(name+'.png'),dpi=DPI)
            plt.close(fig)


if __name__=='__main__':
    main()
