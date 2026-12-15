"""Comprobación exploratoria post hoc de Kaistiaceae. No es una prueba de validación."""
import numpy as np
import pandas as pd

def familia(out,kaiju,mags,api):
    et=api.ET
    trio={665467,81895,1293440}
    profiles=[]; groups=[]; units=[]
    for cat,path in [('Kaiju',kaiju),('MAG',mags)]:
        m,tx,x,_,sup,_=api.inputs(path,cat)
        if cat=='Kaiju':
            family=tx.family_name.eq('Kaistiaceae')
            assert family.sum()==12 and trio.issubset(tx.index[family]) and tx.loc[family,'family_taxid'].nunique()==1
            subsets={'Familia':family,'Sin las tres':family & ~tx.index.isin(trio),'Tres focales':tx.index.isin(trio)}
        else:
            family=tx.classification.str.contains(r'(?:^|;)f__Kaistiaceae(?:;|$)',regex=True)
            assert family.sum()==5
            subsets={'Familia':family}
        for i in tx.index[family]:
            units.append(dict(catalogo=cat,id=i,nombre=tx.loc[i,'nombre'],familia='Kaistiaceae',focal=int(i in trio)))
        for label,use in subsets.items():
            count=x[:,use].sum(1)
            total=x.sum(1)
            frac=count/total
            assert (frac>0).all()
            support=(sup[:,use]>=(100 if cat=='Kaiju' else .5)).sum(1)
            for (site,depth),z in m.groupby(['locality','depth_cm']):
                ix=[z.index[z.restoration4==s].to_numpy() for s in et]
                c=ix[4][0]
                r=np.log2(frac/frac[c])
                stats=np.array([r[k].mean() for k in ix[:4]])[:,None]
                desc=api.describe(stats)
                consistent=all(api.monotone(np.array([stats[0,0],stats[1,0],r[j],stats[3,0]])[:,None])[0]==api.monotone(stats)[0] for j in ix[2])
                common=dict(catalogo=cat,subconjunto=label,n_unidades=int(sum(use)),sitio=site,cm=depth)
                groups.append(dict(**common,**{k:desc[k][0] for k in ['direccion','balance','cruce','distancia_ganada']},
                    orden_cada_I=int(consistent),**{'razon_'+s:2**stats[j,0] for j,s in enumerate('DEIA')},
                    **{'pct_'+s:100*frac[ix[j]].mean() for j,s in enumerate('DEIAC')},
                    **{'n_apoyo_'+s:int(min(support[ix[j]])) for j,s in enumerate('DEIAC')}))
                for k,idx in enumerate(ix):
                    for j in idx:
                        profiles.append(dict(**common,estadio='DEIAC'[k],muestra=m.sample_id[j],perfil=m.profile_id[j],conteo=count[j],
                          total=total[j],pct=100*frac[j],razon=frac[j]/frac[c],log2=r[j],n_con_apoyo=support[j]))
    gf=pd.DataFrame(groups)
    check=gf.query('sitio=="Cozumel" and catalogo=="Kaiju"')
    for _,part in check.groupby('subconjunto'):
        assert list(part.cm)==[5,20,40] and part.direccion.eq('Disminuye').all() and part.orden_cada_I.eq(1).all()
        assert list(part.balance)==['Diverge','Converge','Converge']
        assert list(part.cruce)==['Sin cruce','Descendente','Sin cruce']
    api.csv(gf,out/'14_Kaistiaceae.csv')
    api.csv(pd.DataFrame(profiles),out/'15_Kaistiaceae_perfiles.csv')
    api.csv(pd.DataFrame(units),out/'16_Kaistiaceae_unidades.csv')
