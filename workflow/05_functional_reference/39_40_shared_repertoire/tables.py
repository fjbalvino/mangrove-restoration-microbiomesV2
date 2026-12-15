"""Supplement tables S3 and S6 from the new outputs, in display order."""
from pathlib import Path
import pandas as pd
import sys


def generate(prev, current, out):
    def result(folder,n):
        paths=list(folder.glob(f'{n}_*[0-9]'))
        if len(paths)!=1:
            raise ValueError('Expected a single run of '+str(n))
        return paths[0]
    s37=result(prev,37)
    s38=result(prev,38)
    s39=result(current,39)/'resultados'
    s40=result(current,40)
    out.mkdir(exist_ok=False,parents=True)
    def save(tag,data,names,fmt='%.2f'):
        assert len(data)==(10 if tag=='S3D' else 9) and not data.isna().any().any()
        data.to_csv(out/('Table_'+tag+'.tsv'),index=False,header=names.split('|'),sep='\t',float_format=fmt)
    x=pd.read_csv(s40/'proximidad.csv')
    g=x[x.grupo.isin(['nucleo','fuera_nucleo'])].pivot(index=['sitio','cm'],
        columns=['capa','grupo'],values='reduccion_pct_recentrada').reset_index()
    a=g[['sitio','cm']].copy()
    a.columns=['Site','Depth']
    a['KO']=g['KO','nucleo']
    a['Pfam']=g['PFAM','nucleo']
    a['KO_rest']=g['KO','fuera_nucleo']
    a['Pfam_rest']=g['PFAM','fuera_nucleo']
    save('S3A',a.drop(columns='Depth').assign(Site=a.Site+' '+a.Depth.astype(str)),
         'Site, cm|KO core|Pfam core|KO rest|Pfam rest')
    x=pd.read_csv(s39/'06_detalle.csv').pivot(index=['localidad','cm'],columns='panel',values='nivel')
    save('S3B',x[['Sqr','AprAB','DsrAB','aclAB']].reset_index(),
         'Site|cm|Sqr|AprAB|DsrAB|AclAB','%.3f')
    x=pd.read_csv(s38/'11_por_estrato.csv')
    assert (x.acerca+x.aleja+x.variable==17).all()
    save('S3C',x[['sitio','cm','acerca_base','acerca','aleja','variable']],
         'Site|cm|Primary|Closer|Farther|Mixed')
    x=pd.read_csv(s40/'nucleo.csv')
    x['subset']=x.capa.replace({'PFAM':'Pfam'})+' '+x.umbral_pct.map(lambda u: f'{u:g}%' if u else 'detected')
    save('S3D',x[['subset','nucleo','evaluados','q_BH_005']],'Core|Members|Tested|Hits')
    x=pd.read_csv(s37/'15_avanzado.csv')
    save('S6',x[['sitio','cm','g_Ambiente','g_Kaiju','g_MAG','g_KO','g_Pfam']],
         'Site|cm|Chemistry|Kaiju|MAG|KO|Pfam')


if __name__=='__main__':
    generate(*map(Path,sys.argv[1:]))
