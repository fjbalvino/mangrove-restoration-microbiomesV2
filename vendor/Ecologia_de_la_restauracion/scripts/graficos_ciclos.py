"""Figuras del bloque 6.8–6.12 y atlas completo; sin MAG ni redes."""
from pathlib import Path
import json, textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import FancyArrowPatch

NAMES={'C':'Carbono','N':'Nitrógeno','S':'Azufre','P':'Fósforo','CH4_C1':'Metano y C1'}
STAGES=['Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved']
ES=['Degradado','Temprano','Intermedio','Avanzado','Conservado']
COLORS=dict(zip(STAGES,['#b23a48','#df8f2d','#4d90a4','#375e97','#247247']))
SITES=['Carmen','Cozumel','Tuxpan']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,'axes.labelsize':9,
                     'xtick.labelsize':8,'ytick.labelsize':8,'pdf.fonttype':42,'svg.fonttype':'none',
                     'axes.spines.top':False,'axes.spines.right':False})

def make_all(root,out,only=None):
    root=Path(root);out=Path(out);figdir=out/'figuras';figdir.mkdir(exist_ok=True)
    read=lambda n:pd.read_csv(out/(n+'.tsv'),sep='\t')
    d=read('profundidad_por_ciclo').query('variant=="primary"')
    cv=read('convergencia_por_ciclo').query('variant=="primary"')
    values=read('valores_parcela_profundidad');groups=read('grupos_216')
    pt=read('procesos_y_quimica_pruebas');pv=read('procesos_y_quimica_valores')
    summary=read('resumen_ciclos').set_index('cycle')
    elig=pd.read_csv(root/'datos/eligibility.tsv',sep='\t').set_index('KO')
    scope=pd.read_csv(root/'datos/scope.tsv',sep='\t').drop_duplicates(['cycle','KO'])
    catalog=pd.read_csv(root/'datos/catalogo_kegg.tsv',sep='\t',header=None,names=['KO','description']).set_index('KO').description.to_dict()
    selections={}
    for c in NAMES:
        x=d[d.cycle.eq(c)].assign(magnitude=lambda t:t.mediana_log2.abs()).sort_values(['p_Holm_ciclo','magnitude','KO'],ascending=[True,False,True])
        selections[c]=['K15864','K00284'] if c=='N' else x.KO.head(2).tolist()
    (out/'seleccion_ejemplos.json').write_text(json.dumps(selections,indent=2))
    def gene(ko):return catalog.get(ko,ko).split(';')[0].replace('E3.1.4.46, ','').replace('OGDH, ','')
    def label(ko):return f'{gene(ko)} · {ko}'
    page_order=[]
    def finish(fig,name,atlas=None,png=True):
        if atlas:page_order.append(name)
        if only is not None and name not in only:
            plt.close(fig)
            return
        if png:fig.savefig(figdir/(name+'.png'),dpi=600,facecolor='white')
        fig.savefig(figdir/(name+'.pdf'),facecolor='white')
        if atlas:atlas.savefig(fig)
        plt.close(fig)
    def profiles(kos,c,relative=False):
        fig,axes=plt.subplots(len(kos),3,figsize=(7.5,max(3.4,2.35*len(kos))),squeeze=False,sharex=True)
        for row,k in enumerate(kos):
            sub=values[values.KO.eq(k)];stats=d[(d.cycle.eq(c))&d.KO.eq(k)].iloc[0]
            for j,loc in enumerate(SITES):
                ax=axes[row,j]
                for _,g in sub[sub.locality.eq(loc)].groupby('profile_id'):
                    ax.plot(g.depth_cm,2**g.log2_relativo_5 if relative else g.log2,marker='o',ms=3,lw=1.1,color=COLORS[g.stage.iloc[0]],alpha=.9)
                ax.set_xticks([5,20,40]);ax.grid(alpha=.16);ax.set_xlabel('Profundidad (cm)')
                ax.set_title(f'{"ABC"[j]}  {loc}' if row==0 else loc)
                if relative:
                    ax.set_yscale('log',base=2);ax.axhline(1,color='#777777',lw=.7)
                if j==0:ax.set_ylabel(label(k)+'\n'+('Razón respecto a 5 cm' if relative else 'log₂ (KO / referencia)'))
            axes[row,1].text(.5,1.23,f'40/5: razón mediana {stats.razon_mediana:.2f}; ↓ {int(stats.disminuyen)}/17; p Holm = {stats.p_Holm_ciclo:.4g}',transform=axes[row,1].transAxes,ha='center',fontsize=8)
        handles=[plt.Line2D([],[],color=COLORS[s],marker='o',ms=3,lw=1,label=e) for s,e in zip(STAGES,ES)]
        fig.legend(handles=handles,loc='lower center',ncol=5,frameon=False,fontsize=8)
        fig.suptitle(NAMES[c]+' · '+('cambio respecto a 5 cm' if relative else 'perfiles pareados'),fontsize=12)
        fig.subplots_adjust(left=.14,right=.98,bottom=.24 if len(kos)==1 else .16,top=.74 if len(kos)==1 else .84,hspace=.75,wspace=.3)
        return fig
    def groupplot(c):
        fig,axes=plt.subplots(2,3,figsize=(7.5,5.0),sharex=True)
        for row,k in enumerate(selections[c]):
            v=values[values.KO.eq(k)&~values.stage.eq('Intermediate restoration')]
            for j,loc in enumerate(SITES):
                ax=axes[row,j]
                for _,g in v[v.locality.eq(loc)].groupby('profile_id'):
                    s=g.stage.iloc[0];ax.plot(g.depth_cm,g.log2,marker='o',ms=3,color=COLORS[s],lw=1.2,ls='-' if s in STAGES[3:] else '--')
                ax.set_title(loc);ax.set_xticks([5,20,40]);ax.set_xlabel('Profundidad (cm)');ax.grid(alpha=.16)
                if j==0:ax.set_ylabel(label(k)+'\nlog₂ (KO / referencia)')
            q=groups[groups.KO.eq(k)].q_BH.min()
            axes[row,1].text(.5,1.2,f'Mínimo q BH: {q:.3g}',ha='center',transform=axes[row,1].transAxes,fontsize=8)
        fig.suptitle(NAMES[c]+' · (Avanzado + Conservado) − (Degradado + Temprano)',fontsize=10.5)
        hs=[plt.Line2D([],[],color=COLORS[s],ls='-' if s in STAGES[3:] else '--',label=ES[STAGES.index(s)]) for s in [STAGES[0],STAGES[1],STAGES[3],STAGES[4]]]
        fig.legend(handles=hs,loc='lower center',ncol=4,frameon=False,fontsize=8)
        fig.subplots_adjust(left=.14,right=.98,bottom=.15,top=.85,wspace=.3,hspace=.65)
        return fig
    def mapfig(c):
        fig,ax=plt.subplots(figsize=(7.5,4.2));ax.set(xlim=(0,10),ylim=(0,5));ax.axis('off')
        def box(x,y,t):ax.text(x,y,t,ha='center',va='center',fontsize=10,bbox=dict(boxstyle='round,pad=.4',fc='#edf2f5',ec='#aab9c3'))
        def arrow(x1,y1,x2,y2,t,ok=True):
            ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',mutation_scale=12,lw=1.3,color='#27647a' if ok else '#909090',linestyle='-' if ok else '--'))
            ax.text((x1+x2)/2,(y1+y2)/2+.25,t,ha='center',va='bottom',fontsize=8,color='#244858' if ok else '#666666',bbox=dict(fc='white',ec='none',pad=.8))
        if c=='C':
            for x,y,t in [(1,3.7,'CO₂'),(6,3.7,'Carbono celular'),(1,1.6,'Piruvato'),(5,1.6,'Acetil-CoA'),(9,1.6,'Acetato'),(1,.3,'CO'),(6,.3,'CO₂')]:box(x,y,t)
            arrow(1.8,3.7,4.8,3.7,'Calvin: rbcL + PRK\nrTCA: aclAB + otros componentes')
            arrow(2,1.6,3.8,1.6,'PDH / PFOR');arrow(6.2,1.6,8.1,1.6,'Pta–AckA');arrow(1.6,.3,5.3,.3,'CoxLMS')
            note='Esquema parcial: fijación, metabolismo central y CO.\nInventario comunitario ≠ dirección, autotrofía neta ni flujo de carbono.'
        elif c=='S':
            for x,y,t in [(1,3.6,'Sulfato'),(4,3.6,'APS'),(7,3.6,'Sulfito'),(9,1.7,'Sulfuro'),(5,1.7,'Azufre oxidado'),(1,.2,'Tiosulfato'),(6,.2,'Sulfato')]:box(x,y,t)
            arrow(1.9,3.6,3.4,3.6,'Sat');arrow(4.5,3.6,6.3,3.6,'AprAB');arrow(7.7,3.3,8.9,2.2,'DsrAB');arrow(8,1.7,6.2,1.7,'Sqr');arrow(2,.2,5.3,.2,'SoxAXBYZ + componentes')
            note='DsrAB/AprAB pueden participar en procesos reductivos u oxidativos.\nLa anotación KO no fija la dirección ni demuestra sulfatorreducción.'
        elif c=='P':
            for x,y,t in [(1,3.7,'P orgánico'),(6,3.7,'Fosfato externo'),(6,1.5,'Fosfato celular'),(1,1.5,'Polifosfato')]:box(x,y,t)
            arrow(2.2,3.7,4.7,3.7,'PhoA / PhoD (alternativas)');arrow(6,3.1,6,2.0,'PstSCAB');arrow(4.7,1.7,2.2,1.7,'Ppk1');arrow(2.2,1.1,4.7,1.1,'PPX / GppA')
            note='Captación, mineralización y reserva son funciones distintas.\nPPX/GppA es multifuncional; Pst no demuestra por sí solo limitación de P.'
        else:
            for x,y,t in [(1,3.7,'CO₂ / acetato / C1'),(6,3.7,'CH₄'),(6,1.9,'Metanol'),(1,1.9,'Formaldehído'),(1,.2,'C celular (RuMP)'),(6,.2,'CO₂')]:box(x,y,t)
            arrow(2.8,3.7,5.3,3.7,'Metanogénesis: McrABG*',False);arrow(6,3.1,6,2.4,'pMMO*',False);arrow(4.9,1.9,2.4,1.9,'MxaFI*',False);arrow(1,1.3,1,.6,'Hps–Phi');arrow(2.4,1.5,5.3,.3,'Oxidación de C1')
            note='*No estimable en el contraste pareado de 51 muestras.\nAmo/Pmo requiere resolver homología; el panel C1 no equivale a metanogénesis.'
        ax.text(5,4.8,NAMES[c]+' · mapa de reacciones representativas',ha='center',fontsize=12,fontweight='bold')
        fig.text(.5,.018,note,ha='center',fontsize=8)
        fig.subplots_adjust(left=.025,right=.975,bottom=.15,top=.98)
        return fig
    def processplot(c,convergence=False):
        x=pt[pt.cycle.eq(c)];n=len(x);fig,axes=plt.subplots(n,3,figsize=(7.5,max(3.5,1.42*n)),squeeze=False)
        for row,r in enumerate(x.itertuples()):
            val=pv[(pv.cycle.eq(c))&pv.proceso.eq(r.proceso)]
            chemical=r.unidad=='quimica_original';name={'s_2_umol':'Sulfuro','p_po4_3_umol_l':'Fosfato','n_nh4plus_umol_l':'Amonio'}.get(r.proceso,r.proceso)
            for j,loc in enumerate(SITES):
                ax=axes[row,j]
                g=val[val.locality.eq(loc)]
                if convergence:
                    g=g[g.depth_cm.eq(40)]
                    for q,s in enumerate(STAGES):
                        a=g[g.stage.eq(s)].distancia_conservado
                        ax.scatter(np.full(len(a),q),a,s=13,color=COLORS[s]);
                        if len(a):ax.plot([q-.15,q+.15],[a.mean()]*2,color=COLORS[s],lw=2)
                    ax.set_xticks(range(5),['D','T','I','A','C']);ax.set_xlabel('Estadio')
                else:
                    for _,a in g.groupby('profile_id'):ax.plot(a.depth_cm,a.cambio_5,marker='o',ms=2.5,lw=1,color=COLORS[a.stage.iloc[0]],alpha=.85)
                    ax.set_xticks([5,20,40]);ax.axhline(0,lw=.5,c='#777777')
                    if row==n-1:ax.set_xlabel('Profundidad (cm)')
                ax.grid(alpha=.12)
                if row==0:ax.set_title(f'{"ABC"[j]}  {loc}')
                if j==0:ax.set_ylabel(name+'\n'+(('Distancia química' if chemical else 'Distancia (log₂)') if convergence else ('Δ concentración' if chemical else 'log₂(x/x₅)')),fontsize=8)
            q=r.p_Holm_convergencia_procesos if convergence else r.p_Holm_procesos
            axes[row,2].text(1.03,.5,f'p Holm\n{q:.4g}',transform=axes[row,2].transAxes,va='center',fontsize=7)
        fig.suptitle(NAMES[c]+' · '+('referencia local a 40 cm' if convergence else ('reacciones y química' if c in ['N','S','P'] else 'reacciones')),fontsize=12)
        hs=[plt.Line2D([],[],color=COLORS[s],marker='o',ms=3,lw=1,label=e) for s,e in zip(STAGES,ES)]
        fig.legend(handles=hs,loc='lower center',ncol=5,frameon=False,fontsize=7)
        fig.subplots_adjust(left=.14,right=.87,bottom=.29 if n==1 else .14,top=.79 if n==1 else .91,hspace=.6,wspace=.32)
        return fig
    def close_summary():
        fig,axes=plt.subplots(4,3,figsize=(7.5,6.0),sharex=True)
        for i,c in enumerate(['C','S','P','CH4_C1']):
            x=cv[cv.cycle.eq(c)]
            for j,loc in enumerate(SITES):
                v=x[loc];a=(v< -1e-12).sum();b=(v>1e-12).sum();z=len(v)-a-b
                ax=axes[i,j];ax.barh([0],[100*a/len(v)],color='#298b79');ax.barh([0],[100*b/len(v)],left=100*a/len(v),color='#c27c4c')
                if z:ax.barh([0],[100*z/len(v)],left=100*(a+b)/len(v),color='#aaaaaa')
                ax.set_yticks([]);ax.set_xlim(0,100);ax.text(.02,.84,f'{a}/{len(v)} más cerca',transform=ax.transAxes,fontsize=8)
                if j==0:ax.set_ylabel(NAMES[c],fontsize=10)
                if i==0:ax.set_title(loc)
                if i==3:ax.set_xlabel('% de KO del ciclo')
        fig.suptitle('Parecido al conservado local a 40 cm',fontsize=12)
        fig.text(.5,.018,'Verde: Intermedio/Avanzado más cerca; marrón: más lejos que Degradado/Temprano.\nSon direcciones descriptivas: ningún KO supera Holm en el contraste conjunto.',ha='center',fontsize=8)
        fig.subplots_adjust(left=.14,right=.98,bottom=.15,top=.88,hspace=.75,wspace=.2)
        return fig
    with PdfPages(out/'Atlas_ciclos_completo.pdf') as atlas:
        for c in NAMES:
            if c!='N':finish(mapfig(c),'mapa_'+c,atlas)
            finish(profiles(selections[c],c),'perfiles_'+c,atlas)
            finish(profiles(selections[c],c,True),'cambio_relativo_'+c,atlas)
            finish(groupplot(c),'grupos_'+c,atlas)
            finish(processplot(c),'procesos_'+c,atlas)
            finish(processplot(c,True),'procesos_convergencia_'+c,atlas)
            # Every eligible KO: paired profiles, direction test and local convergence.
            ks=sorted(d[d.cycle.eq(c)].KO)
            for start in range(0,len(ks),6):
                finish(profiles(ks[start:start+6],c),'atlas_perfiles_'+c+f'_{start//6+1:02}',atlas,png=False)
            # Ordered by primary KEGG/curated source, without pretending multifunctional KO are unique reactions.
            sources=scope[scope.cycle.eq(c)].set_index('KO').source
            ordered=d[d.cycle.eq(c)].assign(source=lambda t:t.KO.map(sources)).sort_values(['source','KO'])
            for page,start in enumerate(range(0,len(ordered),35),1):
                sub=ordered.iloc[start:start+35];n=len(sub)
                page_height=max(3.8,0.21*n+1.9)
                fig,axes=plt.subplots(1,2,figsize=(8.2,page_height),sharey=True,gridspec_kw={'width_ratios':[1,1.25]})
                ypos=np.arange(n);axes[0].barh(ypos,-sub.disminuyen,color='#377caa');axes[0].barh(ypos,sub.aumentan,color='#c88c3a')
                axes[0].set_yticks(ypos,[f'{k}{" *" if q<.05 else ""}' for k,q in zip(sub.KO,sub.p_Holm_ciclo)],fontsize=7)
                axes[0].set_xlim(-18,18);axes[0].set_xticks([-17,-10,0,10,17],['17','10','0','10','17']);axes[0].set_xlabel('Disminuyen ← parcelas → Aumentan')
                cc=cv[cv.cycle.eq(c)].set_index('KO').loc[sub.KO]
                for j,loc in enumerate(SITES):axes[1].scatter(cc[loc],ypos+(j-1)*.17,s=9,label=loc,color=['#684b9b','#ca842b','#328f8a'][j])
                axes[1].axvline(0,c='#777777',lw=.6);axes[1].set_xlabel('Δ distancia a conservado a 40 cm\n← más cerca | más lejos → (log₂)');axes[1].legend(fontsize=7,loc='upper right')
                for ax in axes:ax.grid(axis='x',alpha=.15)
                axes[0].invert_yaxis();fig.suptitle(f'{NAMES[c]} · todos los KO · hoja {page}',fontsize=12)
                fig.text(.5,.015,'* p Holm por ciclo < 0.05, signos 40–5. Derecha: contraste local I/A menos D/T.\nNingún contraste conjunto de acercamiento supera Holm. Descripciones y fuentes completas en TSV.',ha='center',fontsize=8)
                fig.subplots_adjust(left=.12,right=.98,bottom=.9/page_height,top=1-.5/page_height,wspace=.22)
                finish(fig,'atlas_pruebas_'+c+f'_{page:02}',atlas,png=False)
        finish(close_summary(),'convergencia_ciclos',atlas)
    if only is not None:
        import fitz
        merged=fitz.open()
        for name in page_order:
            with fitz.open(figdir/(name+'.pdf')) as part:merged.insert_pdf(part)
        temporary=out/'atlas_recompuesto_temporal.pdf';merged.save(temporary,deflate=True);merged.close()
        (out/'Atlas_ciclos_completo.pdf').write_bytes(temporary.read_bytes());temporary.unlink()
    inventory=[]
    for f in sorted(figdir.glob('*.png')):
        from PIL import Image
        with Image.open(f) as im:inventory.append({'file':str(f),'width':im.width,'height':im.height})
    (out/'figuras_inventario.json').write_text(json.dumps(inventory,indent=2))
    return selections

if __name__=='__main__':
    import sys
    root=Path(__file__).resolve().parents[1]
    out=Path(sys.argv[1]) if len(sys.argv)>1 else Path((root/'resultados/LATEST.txt').read_text().strip())
    make_all(root,out)
