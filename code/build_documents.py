"""Build editable manuscript and supplement from verified frozen summaries."""
from pathlib import Path
import json,re,shutil
import pandas as pd
import numpy as np
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT,WD_CELL_VERTICAL_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from PIL import Image
from format_review import format_review

ROOT=Path(__file__).resolve().parent.parent
editorial=json.loads((ROOT/'inputs/editorial_content.json').read_text())
TITLE=editorial['TITLE']; RUNNING=editorial['RUNNING']; KEYWORDS=editorial['KEYWORDS']
BIB=editorial['BIB']; CAPTIONS=editorial['CAPTIONS']
SUPP_METHODS=editorial['SUPP_METHODS']; AUTHOR_NOTES=editorial['AUTHOR_NOTES']
OUT=ROOT/'regenerated_documents';OUT.mkdir(exist_ok=True)
DATA=ROOT/'source_data'
FIG=ROOT/'regenerated_figures' if (ROOT/'regenerated_figures').exists() else ROOT/'figures'
md=(ROOT/'documents/manuscript.md').read_text()
keys=[]
for group in re.findall(r'\[@([^]]+)\]',md):
 for key in group.split(';'):
  assert key in BIB,key
  if key not in keys: keys.append(key)
refno={k:i+1 for i,k in enumerate(keys)}
def cites(s):
 return re.sub(r'\[@([^]]+)\]',lambda m:'['+', '.join(str(refno[k]) for k in m[1].split(';'))+']',s)

def setup(label):
 d=Document(); sec=d.sections[0]
 sec.page_width=Inches(8.27);sec.page_height=Inches(11.69)
 sec.top_margin=Inches(.72);sec.bottom_margin=Inches(.72);sec.left_margin=Inches(.78);sec.right_margin=Inches(.78)
 sec.header_distance=Inches(.28);sec.footer_distance=Inches(.28)
 styles=d.styles
 for el in styles.element.xpath('.//w:pBdr'):
  el.getparent().remove(el)
 for name in ['Normal','Title','Subtitle','Heading 1','Heading 2','Heading 3','Caption']:
  st=styles[name];st.font.name='Arial';st.font.color.rgb=RGBColor(0,0,0)
 styles['Normal'].font.size=Pt(11)
 styles['Normal'].paragraph_format.line_spacing=1.35
 styles['Normal'].paragraph_format.space_after=Pt(7)
 styles['Normal'].paragraph_format.widow_control=True
 for name,size in [('Heading 1',13),('Heading 2',11),('Heading 3',10.5)]:
  styles[name].font.size=Pt(size);styles[name].font.bold=True
  styles[name].paragraph_format.space_before=Pt(12);styles[name].paragraph_format.space_after=Pt(5)
  styles[name].paragraph_format.keep_with_next=True
 styles['Title'].font.size=Pt(18);styles['Title'].font.bold=True
 styles['Title'].paragraph_format.space_after=Pt(14)
 h=sec.header.paragraphs[0];h.text=label;h.style=styles['Normal'];h.paragraph_format.space_after=Pt(0)
 for r in h.runs:r.font.size=Pt(8);r.font.color.rgb=RGBColor.from_string('555555')
 f=sec.footer.paragraphs[0];f.alignment=WD_ALIGN_PARAGRAPH.RIGHT
 fld=OxmlElement('w:fldSimple');fld.set(qn('w:instr'),'PAGE');f._p.append(fld)
 d.core_properties.title=TITLE;d.core_properties.author='Francisco J. Balvino-Olvera and coauthors'
 d.core_properties.subject='Mangrove sediment microbiome restoration'
 return d

def para(d,text,size=None,spacing=None,keep=False):
 p=d.add_paragraph();text=cites(text)
 # Italicize gene symbols where the name is a gene rather than a protein complex.
 for chunk in re.split(r'(\b(?:gltS|nirS|dsrA|ppk1|rbcL|nrfA|cynS|hps|phi)\b)',text):
  r=p.add_run(chunk)
  if re.fullmatch(r'(gltS|nirS|dsrA|ppk1|rbcL|nrfA|cynS|hps|phi)',chunk):r.italic=True
  if size:r.font.size=Pt(size)
 if spacing:p.paragraph_format.line_spacing=spacing
 p.paragraph_format.keep_with_next=keep
 return p

def caption(d,title,text='',size=9):
 p=d.add_paragraph();p.paragraph_format.line_spacing=1.05;p.paragraph_format.space_after=Pt(5)
 # Only the figure/table label is bold, following the user's editorial preference.
 m=re.match(r'((?:Supplementary )?(?:Figure|Table)\s+\S+\.)\s*(.*)',title)
 if m:
  p.add_run(m[1]+' ').bold=True;p.add_run(m[2])
 else:p.add_run(title)
 if text:p.add_run(' '+text)
 for r in p.runs:r.font.size=Pt(size)
 return p

def table(d,headers,rows,widths=None,size=9):
 t=d.add_table(rows=1,cols=len(headers));t.alignment=WD_TABLE_ALIGNMENT.CENTER;t.autofit=False
 widths=widths or [6.71/len(headers)]*len(headers)
 for col,w in zip(t.columns,widths):col.width=Inches(w)
 for i,h in enumerate(headers):t.rows[0].cells[i].text=str(h)
 for row in rows:
  cells=t.add_row().cells
  for i,v in enumerate(row):cells[i].text=str(v)
 for ri,row in enumerate(t.rows):
  trpr=row._tr.get_or_add_trPr();keep=OxmlElement('w:cantSplit');trpr.append(keep)
  if ri==0:
   rep=OxmlElement('w:tblHeader');trpr.append(rep)
  for ci,cell in enumerate(row.cells):
   cell.width=Inches(widths[ci]);cell.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
   tc=cell._tc.get_or_add_tcPr();borders=OxmlElement('w:tcBorders')
   for edge in ['top','left','bottom','right']:
    e=OxmlElement('w:'+edge);e.set(qn('w:val'),'single');e.set(qn('w:sz'),'4');e.set(qn('w:color'),'D9D9D9');borders.append(e)
   tc.append(borders);marg=OxmlElement('w:tcMar')
   for edge in ['top','bottom','left','right']:
    e=OxmlElement('w:'+edge);e.set(qn('w:w'),'65');e.set(qn('w:type'),'dxa');marg.append(e)
   tc.append(marg)
   if ri==0:
    sh=OxmlElement('w:shd');sh.set(qn('w:fill'),'E7E9EC');tc.append(sh)
   for p in cell.paragraphs:
    p.paragraph_format.space_after=Pt(1);p.paragraph_format.space_before=Pt(1);p.paragraph_format.line_spacing=1.03
    p.alignment=WD_ALIGN_PARAGRAPH.LEFT if ci==0 else WD_ALIGN_PARAGRAPH.CENTER
    for r in p.runs:r.font.size=Pt(size);r.font.bold=(ri==0)
 d.add_paragraph().paragraph_format.space_after=Pt(0)
 return t

def figure(d,key,height=None):
 d.add_page_break()
 p=d.add_paragraph();p.alignment=WD_ALIGN_PARAGRAPH.CENTER
 p.paragraph_format.space_after=Pt(6);p.paragraph_format.line_spacing=1
 iw,ih=Image.open(FIG/(key+'.png')).size
 width=min(6.65,height*iw/ih) if height else 6.65
 shape=p.add_run().add_picture(str(FIG/(key+'.png')),width=Inches(width))
 title,text,alt=CAPTIONS[key];shape._inline.docPr.set('descr',alt);shape._inline.docPr.set('title',title)
 caption(d,title,text)
 # Alt text remains in the image metadata; do not duplicate it visibly.

def pnum(x):return f'{x:.4g}'
def rd(name):return pd.read_csv(DATA/name,sep='\t')
def newtable(d,title,note=''):
 d.add_page_break();caption(d,title,size=10)
 if note:para(d,note,size=9,spacing=1.1)

counts={}
for section in ['Abstract','Introduction','Materials and Methods','Results','Discussion']:
 m=re.search(r'^## '+section+r'\n(.*?)(?=\n## |\Z)',md,re.M|re.S)
 text=re.sub(r'^### .*$', '',m[1],flags=re.M)
 counts[section]=len(re.findall(r"\b[\w]+(?:[’'−–-][\w]+)*\b",cites(text)))
counts['main_body']=sum(counts[s] for s in ['Introduction','Materials and Methods','Results','Discussion'])
counts.update({'main_figures':5,'main_tables':1,'references':len(keys),'abstract_max':250,'body_max':5000})
assert counts['Abstract']<=250 and counts['main_body']<=5000 and len(TITLE)<=150 and len(RUNNING)<=40
(OUT/'editorial_counts.json').write_text(json.dumps(counts,indent=2))

d=setup(RUNNING)
d.add_paragraph(TITLE,'Title')
para(d,'Francisco J. Balvino-Olvera¹˒⁴, Edder D. Bustos-Díaz⁶˒⁷, Roberto Álvarez-Martínez³, Diana Hernández-Oaxaca⁴˒⁵, Irma González-González†, Laura Iveth Méndez-Castro¹˒⁴, Frida López-Ruiz¹, Rosela Pérez-Ceballos² and Mirna Vázquez-Rosas-Landa¹*',size=11,spacing=1.15)
affs=[
'¹ Unidad Académica de Ecología y Biodiversidad Acuática, Instituto de Ciencias del Mar y Limnología, Universidad Nacional Autónoma de México, Ciudad de México, México.',
'² Instituto de Ciencias del Mar y Limnología, Estación El Carmen, Universidad Nacional Autónoma de México, Ciudad del Carmen, México.',
'³ Laboratorio de Biología Computacional y Sistemas Complejos, Facultad de Ciencias Naturales, Universidad Autónoma de Querétaro, Santiago de Querétaro, México.',
'⁴ Secretaría de Ciencia, Humanidades, Tecnología e Innovación (SECIHTI), México.',
'⁵ Red de Estudios Moleculares Avanzados, Campus III, Instituto de Ecología A.C., Xalapa, Veracruz, México.',
'⁶ Naturalis Biodiversity Center, Leiden, Netherlands.',
'⁷ Centro de Investigación sobre el Envejecimiento, Centro de Investigación y de Estudios Avanzados del Instituto Politécnico Nacional, Ciudad de México, México.']
for a in affs:para(d,a,size=9.5,spacing=1.05)
para(d,'† Affiliation pending author confirmation. * Correspondence: Mirna Vázquez-Rosas-Landa; mirnavrl@gmail.com.',size=9.5,spacing=1.05)
para(d,'Running title: '+RUNNING,size=10)
para(d,f'Original Article | The ISME Journal\nMain text: {counts["main_body"]:,} words | Abstract: {counts["Abstract"]} words\n5 figures · 1 table · {len(keys)} references',size=10,spacing=1.1)
d.add_page_break()
for block in md.split('\n\n'):
 block=block.strip()
 if not block or block.startswith('# '):continue
 if block.startswith('## '):
  # Abstract has an immediate paragraph in the source rather than a blank line.
  first,*rest=block.split('\n',1);h=first[3:]
  if h=='Introduction':d.add_page_break()
  d.add_heading(h,1)
  if rest:para(d,rest[0])
  if h=='Abstract':pass
 elif block.startswith('### '):d.add_heading(block[4:],2)
 else:para(d,block)
 if block.startswith('## Abstract'):para(d,'Keywords: '+KEYWORDS,size=10)
d.add_heading('References',1)
JAB={'Nature Communications':'Nat Commun','PLOS ONE':'PLoS One','Environmental Research':'Environ Res','Microbial Ecology':'Microb Ecol','Science of the Total Environment':'Sci Total Environ','Proceedings of the National Academy of Sciences USA':'Proc Natl Acad Sci USA','The ISME Journal':'ISME J','Genome Biology':'Genome Biol','PeerJ Computer Science':'PeerJ Comput Sci','Molecular Biology and Evolution':'Mol Biol Evol','Nucleic Acids Research':'Nucleic Acids Res','Journal of the Royal Statistical Society, Series B':'J R Stat Soc Ser B','Scandinavian Journal of Statistics':'Scand J Stat','Journal of Econometrics':'J Econom','Scientific Reports':'Sci Rep','Journal of Ecology':'J Ecol','Environmental Science & Technology':'Environ Sci Technol','FEMS Microbiology Reviews':'FEMS Microbiol Rev','npj Biofilms and Microbiomes':'npj Biofilms Microbiomes','Journal of Statistical Software':'J Stat Softw'}
for k in keys:
 a,t,j,y,vol,doi=BIB[k];names=a.split(', ')
 if len(names)>=4:a=', '.join(names[:3])+' et al'
 url=doi if doi.startswith('https:') else 'https://doi.org/'+doi
 para(d,f'{refno[k]}. {a}. {t}. {JAB.get(j,j)} {y};{vol}. {url}',size=9.5,spacing=1.05)
newtable(d,'Table 1. Distribution of independent plots and paired metagenomic samples.','Each plot contributes one metagenome at each nominal depth (5, 20 and 40 cm). Entries in stage columns are numbers of plots, not samples.')
table(d,['Locality','Degraded','Early','Intermediate','Advanced','Conserved','Plots','Samples'],[
 ['Carmen',1,1,2,1,1,6,18],['Cozumel',1,1,2,1,1,6,18],['Tuxpan',1,1,1,1,1,5,15],['Total',3,3,5,3,3,17,51]],widths=[1,.73,.56,1.05,.78,.82,.57,.65],size=8.5)
para(d,'Conserved references are CC5, CZ3 and TX1. Two additional conserved plots (CC7 and TX2) contributed environmental measurements only and are excluded here. Stage labels describe spatial conditions and are not a validated chronology.',size=9,spacing=1.1)
for key,height in [('Figure_1_environment',None),('Figure_2_structure_and_core',None),('Figure_3_environmental_functions',None),('Figure_4_vertical_reorganization',None),('Figure_5_reference_proximity',7.4)]:figure(d,key,height)
format_review(d, 'main')
mainpath=OUT/'Mangrove_Restoration_ISME_Manuscript.docx';d.save(mainpath)

s=setup('Supplementary information')
s.add_paragraph('Supplementary information','Title');para(s,TITLE,size=14,spacing=1.15)
para(s,'Francisco J. Balvino-Olvera and coauthors',size=11)
para(s,'This document provides extended methods, nine supplementary tables and three supplementary figures. Supplementary Data 1 supplies machine-readable results, figure inputs, source provenance and the numerical verification record.',spacing=1.2)
s.add_heading('Supplementary Methods',1)
for heading,text in SUPP_METHODS:s.add_heading(heading,2);para(s,text,size=10.5,spacing=1.2)

design=rd('sample_design.tsv');order=['Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved']
rows=[]
for loc in ['Carmen','Cozumel','Tuxpan']:
 for stage in order:
  for plot,g in design[(design.locality==loc)&(design.restoration4==stage)].groupby('plot'):
   g=g.sort_values('depth_cm');r=g.iloc[0]
   year=str(r.year_res);year=year if re.fullmatch(r'\d{4}',year) else '—'
   rows.append([loc,plot,stage.replace(' restoration',''),year,*g.sample_id.tolist()])
newtable(s,'Supplementary Table S1. Canonical plot and sample identities.','The column order fixes the mapping to nominal depths. Coordinates, collection dates and original stage labels are retained in sample_design.tsv. A dash indicates no applicable restoration year.')
table(s,['Locality','Plot','Condition','Year','5 cm','20 cm','40 cm'],rows,widths=[.85,.53,1.25,.55,.84,.84,.85],size=8.8)

facts=json.loads((ROOT/'provenance/verified_facts.json').read_text());env=rd('environment_51_plot_depth_means.tsv')
newtable(s,'Supplementary Table S2. Environmental medians and paired endpoint directions.','There are 17 paired plot profiles. Nutrient medians are expressed relative to the median of all 51 observations of that variable; absolute original values remain in the source-data file. Directions refer to 40 minus 5 cm and do not represent formal tests.')
rows=[]
for key,label in [('salinity','Practical salinity'),('pH','pH'),('redox','Redox (mV)'),('ammoniacal_N','Ammoniacal N / median'),('phosphate','Phosphate / median'),('sulfide','Reported sulfide / median')]:
 f=facts['environment'][key];den=env[key].median() if key in ['ammoniacal_N','phosphate','sulfide'] else 1
 rows.append([label,*[f'{f["median_"+str(z)]/den:.3f}' for z in [5,20,40]],f['increase'],f['decrease']])
table(s,['Variable','5 cm','20 cm','40 cm','Higher at 40','Lower at 40'],rows,widths=[1.65,.8,.8,.8,1.05,1.05])
para(s,'The salinity for TX4_3 is 43.27 in the field summary and 0.775574479 in the integrated metadata; the former is used here. Chemical unit conversion, dilution and assay provenance remain to be documented before interpreting absolute nutrient concentrations.',size=9,spacing=1.1)

s.add_page_break();caption(s,'Supplementary Table S2. Continued.',size=10)
para(s,'B. Archived stage-related tests for the full 171-observation environmental campaign. The global test jointly includes stage and stage × depth (numerator df = 12); the interaction alone has numerator df = 8. BH correction pools 18 tests. These are not tests confined to the 51 metagenomic samples.',size=9,spacing=1.1)
b=rd('archived_environment_stage_tests.tsv')
table(s,['Response','Joint F','Joint P','Joint q','Interaction F','Interaction q'],[[r.variable,f'{r.global_F:.3f}',pnum(r.global_P),pnum(r.global_q),f'{r.interaction_F:.3f}',pnum(r.interaction_q)] for r in b.itertuples()],widths=[1.4,.9,.9,.9,1.2,1.1],size=8.5)
para(s,'Salinity was the only response with joint q ≤ 0.05. Its interaction alone had q = 0.09776. Full rounded test results and convergence, singularity and residual diagnostics are retained in archived_environment_stage_tests.tsv and archived_environment_diagnostics.tsv. The source reported diagnostic flags for temperature, pH and nitrite; some models had singular random-effects fits.',size=9,spacing=1.1)
para(s,'C. Conserved reference heterogeneity at 40 cm. Values are medians of three field cores, not the plot–horizon means in part A. The extra conserved plots have no metagenomes in this cohort.',size=10,keep=True)
table(s,['Locality','Variable','Sequenced reference','Environmental reference'],[['Carmen','Practical salinity','CC5: 36.45','CC7: 52.22'],['Tuxpan','Redox (mV)','TX1: −102','TX2: −25']],widths=[1.05,1.55,1.8,2.0])

newtable(s,'Supplementary Table S3. Community and diversity tests with declared multiplicity families.','A. Global partial tests. Holm correction covers these nine rows. R² is conditional on the corresponding reduced model.')
b=rd('beta_panorama.tsv');fm={'Sitio':'Locality','Condición':'Stage','Profundidad':'Depth'}
table(s,['Layer','Factor','Partial R²','Raw P','Holm P'],[[r.matriz.replace('Taxonomía','Taxonomy'),fm[r.factor],f'{r.R2_parcial:.4f}',pnum(r.p),pnum(r.p_Holm)] for r in b.itertuples()],widths=[1.35,1.35,1.3,1.3,1.3])
para(s,'B. Within-locality depth composition. Holm correction covers these nine rows, separately from A.',size=10,keep=True)
b=rd('beta_profundidad.tsv')
table(s,['Layer','Locality','Plots','R²','Raw P','Holm P'],[[r.matriz.replace('Taxonomía','Taxonomy'),r.sitio,r.parcelas,f'{r.R2_parcial:.4f}',pnum(r.p),pnum(r.p_Holm)] for r in b.itertuples()],widths=[1.2,1.2,.65,1.1,1.2,1.2])
s.add_page_break();caption(s,'Supplementary Table S3. Continued.',size=10)
para(s,'C. Exponential Shannon diversity. Medians and adjusted depth tests use a separate nine-test family.',size=10,keep=True)
b=rd('hill_depth_tests.tsv')
table(s,['Layer','Locality','5 cm','20 cm','40 cm','Holm P'],[[r['Matriz'].replace('Taxonomía','Taxonomy'),r['Sitio'],*[f'{r[z]:.1f}' for z in ['5','20','40']],pnum(r['Holm'])] for _,r in b.iterrows()],widths=[1.2,1.2,1.0,1.0,1.0,1.15])
para(s,'D. Archived preprocessing sensitivity. These are nominal stage-test P values from the earlier manuscript, not multiplicity-adjusted values from A. They use the earlier analysis implementation and should not be interchanged with A.',size=10,keep=True)
rows=pd.read_csv(DATA/'archived_preprocessing_sensitivity.tsv',sep='\t',dtype=str).values.tolist()
table(s,['Layer','Preprocessing','Features','Nominal stage P'],rows,widths=[.8,3.3,1.05,1.4])
para(s,'Archived local dispersion means are available in beta_profundidad.tsv. In Tuxpan, mean distances to the depth centroid increase from 43.60 to 56.28 for KO and from 40.36 to 51.72 for PFAM between 5 and 40 cm. These summaries accompany, rather than replace, the composition tests.',size=9,spacing=1.1)

newtable(s,'Supplementary Table S4. Reference-core coverage by locality and stage.','Percentage of the conserved-reference core at or above 0.01% within-layer relative RPK. Values average horizons within each plot, then plots within locality–stage. The core contains 1,647 KOs and 1,620 PFAM features. Conserved coverage is 100% by construction.')
c=rd('functional_core_plot_mean_summary.tsv');rows=[]
for loc in ['Carmen','Cozumel','Tuxpan']:
 for stage in order:
  r=c[(c.locality==loc)&(c.restoration4==stage)].iloc[0];rows.append([loc,stage.replace(' restoration',''),f'{r.KO:.2f}',f'{r.PFAM:.2f}'])
table(s,['Locality','Stage','KO coverage (%)','PFAM coverage (%)'],rows,widths=[1.25,2.1,1.6,1.6])
para(s,'Across nine degraded plot–horizon samples, KO coverage has median 99.454%, range 88.160–99.818%; PFAM has median 99.444%, range 89.877–99.938%. The all-51-sample core contains 1,370 KOs and 1,413 PFAM features. These definitions do not assess pathway completion or organism-level redundancy.',size=9,spacing=1.1)

newtable(s,'Supplementary Table S5. Biogeochemical coverage, process definitions and interpretation boundaries.','A. Catalogue coverage. Counts overlap among cycles and cannot be summed to obtain the 748 unique catalogue entries or 437 unique eligible KOs.')
c=rd('cobertura_ciclos.tsv');names={'C':'Carbon','N':'Nitrogen','S':'Sulfur','P':'Phosphorus','CH4_C1':'Methane/C1'}
table(s,['Cycle','Catalogued','Eligible','Partial','No row'],[[names[r.ciclo],int(r.evaluados+r.no_elegibles_con_fila+r.sin_fila),r.evaluados,r.no_elegibles_con_fila,r.sin_fila] for r in c.itertuples()],widths=[1.65,1.2,1.2,1.2,1.2])
para(s,'B. Genetic process summaries. Ratio = median 40/5 cm paired representation. Intervals are pointwise 95.1% median intervals on the ratio scale. P values below are the archived within-cycle Holm values, not the panel-wide KO correction.',size=10,keep=True)
p=rd('procesos_y_quimica_pruebas.tsv').query('unidad=="log2_genetico"');e=rd('procesos_elegibilidad.tsv')
rows=[]
for cy in ['C','N','S','P','CH4_C1']:
 for r in p[p.cycle==cy].itertuples():rows.append([names[cy],r.proceso.replace('_','–'),f'{r.razon_mediana:.3f}',f'{2**r.IC_mediana_log2_inferior:.3f}–{2**r.IC_mediana_log2_superior:.3f}',f'{int(r.disminuyen)}/17',pnum(r.p_Holm_procesos)])
table(s,['Cycle','Summary','Ratio','Pointwise interval','Lower','Cycle Holm P'],rows,widths=[.85,1.25,.67,1.55,.65,1.2],size=8.5)
s.add_page_break();caption(s,'Supplementary Table S5. Continued.',size=10)
para(s,'C. Exact KO components and eligibility. A conjunction denotes a geometric mean of specified components, not a genome-resolved pathway.',size=10,keep=True)
rows=[]
for r in e[e.tipo=='genetico'].itertuples():rows.append([r.proceso.replace('Amo_Pmo_historico','Historical Amo/Pmo').replace('_','–'),r.KO.replace(';',', '),'Yes' if r.estimable else 'No'])
table(s,['Process summary','KO components','Estimable in all 51'],rows,widths=[1.6,3.55,1.1],size=8.6)
s.add_page_break();caption(s,'Supplementary Table S5. Continued.',size=10)
para(s,'D. Individual-marker examples and the panel-wide correction. Ratios and pointwise intervals concern 40/5 cm across 17 plots. Support is assessed against all 437 unique KOs. These selected annotations describe represented genetic capacities, not measured process rates.',size=9,spacing=1.1)
marker_names={'K00284':'gltS / N assimilation','K15864':'nirS-like / nitrite or hydroxylamine transformation','K11180':'dsrA / sulfur transformation','K00937':'ppk1 / P storage','K01601':'rbcL / carbon fixation'}
b=rd('illustrative_marker_sensitivity.tsv');rows=[]
for ko,name in marker_names.items():
 r=b[(b.KO==ko)&(b.variant=='primary')].iloc[0]
 stable=int((b[b.KO==ko].p_Holm_437<.05).sum())
 rows.append([name,ko,f'{r.razon_mediana:.3f}',f'{2**r.IC_mediana_log2_inferior:.3f}–{2**r.IC_mediana_log2_superior:.3f}',f'{int(r.disminuyen)}/17',pnum(r.p_Holm_437),f'{stable}/5'])
table(s,['Annotation','KO','Ratio','Pointwise interval','Lower','Holm P','Supported variants'],rows,widths=[1.55,.68,.57,1.2,.57,.68,1.15],size=8.3)
para(s,'rbcL decreases in 16/17 plots, but adjusted P ranges from approximately 0.103 to 0.106 across variants; it is not a robust panel-wide discovery. gltS is ferredoxin-dependent glutamate synthase and reflects an N-assimilation annotation; it does not measure nitrogen removal. The same genes are plotted in Figure S2, so the sensitivity check is not independent biological replication.',size=9,spacing=1.1)
para(s,'E. Interpretation boundaries. K15864 is nirS-like but also includes hydroxylamine-reductase assignments. Nar/Nxr and historical Amo/Pmo annotations require specificity checks. AprAB and DsrAB do not establish net oxidative or reductive direction without further resolution. SoxAXBYZ omits alternative components and is not a complete sulfur-cycle measure. Hps–Phi reports formaldehyde assimilation; it is not a methanogenesis marker. McrABG, the historical Amo/Pmo conjunction and MxaFI were not eligible. Missing or ambiguous assignments remain unresolved rather than biologically absent. No carbon-transformation rate or methane measurement was available. Anammox is bacterial: missing hzsABC/hdh assignments leave its occurrence unresolved, independently of the specific archaeal coverage problem affecting methanogenesis.',size=9,spacing=1.1)

newtable(s,'Supplementary Table S6. Chemical covariation before and after removing common depth structure.','R² values are from archived partial redundancy analyses of salinity, redox and transformed phosphate, within locality. The final test permutes whole profiles after removing plot and common depth effects. Holm correction covers all nine rows. Values are reported to the precision preserved in the analysis log.')
vals=[['Taxonomy','Carmen',.263,.062,.245,.801],['Taxonomy','Cozumel',.269,.060,.279,.722],['Taxonomy','Tuxpan',.336,.083,.326,.992],['KO','Carmen',.408,.053,.319,.556],['KO','Cozumel',.367,.062,.278,.742],['KO','Tuxpan',.429,.078,.336,.750],['PFAM','Carmen',.418,.052,.316,.538],['PFAM','Cozumel',.351,.063,.270,.738],['PFAM','Tuxpan',.434,.078,.326,.808]]
table(s,['Layer','Locality','Within-plot R²','Added phosphate','Depth-removed R²','Raw P','Holm P'],[[*r[:2],*[f'{v:.3f}' for v in r[2:]],'1.000'] for r in vals],widths=[.9,.9,1.,1.1,1.1,.65,.65],size=8.5)
para(s,'The residual association is not supported after correction. Neither the unadjusted within-plot R² nor the phosphate increment identifies microbial production, consumption or transport. Removal of a shared depth component changes the estimand and is not an experimental intervention.',size=9,spacing=1.1)

newtable(s,'Supplementary Table S7. Exploratory proximity to conserved references.','A. Equal-stage, equal-locality contrasts. Negative values indicate closer proximity in intermediate/advanced than degraded/early stages. Exact two-sided tests enumerate 86,400 assignments; these four exploratory P values are reported without an additional four-test correction.')
b=rd('global_reference_contrasts.tsv')
rows=[]
for r in b.itertuples():rows.append(['KO Aitchison' if r.medida=='Aitchison' else '437-KO absolute log₂','40 cm' if str(r.contraste)=='40' else '40 − mean(5, 20)',f'{r.diferencia:.4f}',f'{r.p_bilateral:.4f}'])
table(s,['Distance measure','Contrast','Estimate','Exact P'],rows,widths=[2.25,2.1,1.,1.1])
para(s,'B. Local 40-cm patterns. Distance contrasts summarize complete KO composition; counts summarize individual markers and therefore answer a different question. Local values are descriptive.',size=10,keep=True)
table(s,['Locality','KO distance contrast','Markers closer / 437'],[['Carmen','−14.79','302'],['Cozumel','−1.25','153'],['Tuxpan','−0.92','304']],widths=[1.5,2.6,2.3])
para(s,'Only 75 KOs had the closer-proximity direction in all three localities. No KO passed the primary 437-marker Holm correction for reference convergence. In the separate primary stage/interaction family, all 1,311 Holm P values were 1.0. Alternative quantifications do not establish a common robust stage signal. These findings do not demonstrate equivalence, and all proximity comparisons are conditional on one conserved plot per locality.',size=9,spacing=1.1)

newtable(s,'Supplementary Table S8. Environmental associations, annotation enrichment and sensitivity.','A. Archived axis definitions and retained orientations. NDMI and surface-water axes are remotely sensed descriptors; they do not measure sediment moisture or hydroperiod. The three depth records share the landscape descriptors of each plot.')
b=rd('environment_axes_definition.tsv')
table(s,['Axis','Inputs','Major PC1 loadings','Higher scores'],b.values.tolist(),widths=[1.0,1.75,1.65,2.05],size=8.5)
para(s,'MHI uses environmental distance to the locality-specific conserved centroid after median/MAD scaling and inverse min–max transformation, calibrated on 19 plots and 57 horizons. It pools depths. Microbial reference proximity instead compares community composition at matched locality and depth; these two measures are not interchangeable.',size=9,spacing=1.1)
s.add_page_break();caption(s,'Supplementary Table S8. Continued.',size=10)
para(s,'B. Candidate gene–predictor contrasts at q ≤ 0.10. Counts can overlap across axes and depths and must not be added to infer distinct genes. There are 100,000 selected genes and 17 independent plot profiles.',size=9,spacing=1.1)
b=rd('environment_gene_discoveries.tsv')
table(s,['Predictor','Common','5 cm','20 cm','40 cm','Interaction'],b.values.tolist(),widths=[1.65,.85,.85,.85,.85,1.3],size=8.4)
para(s,'C. Aggregate threshold sensitivity across the five environmental axes. No interaction survives q ≤ 0.05. Differences between the counts at separate depths do not test a difference in slopes.',size=10,keep=True)
b=rd('environment_gene_sensitivity_counts.tsv')
table(s,['Quantity','q ≤ 0.10','q ≤ 0.05'],b.values.tolist(),widths=[4.0,1.15,1.2])
para(s,'D. Fixed correction families. The complete families retain unusable fits internally at P = 1; those fits are not discoveries. MHI was corrected separately from the five environmental axes.',size=10,keep=True)
b=rd('environment_gene_test_families.tsv')
table(s,['Predictor group','Family','Tests','Usable','Minimum q'],[[r.predictor_group,r.family,f'{r.tests:,}',f'{r.usable:,}',pnum(r.minimum_q)] for r in b.itertuples()],widths=[1.4,1.5,1.1,1.1,1.25],size=8.3)
s.add_page_break();caption(s,'Supplementary Table S8. Continued.',size=10)
para(s,'E. Annotation enrichment. The primary screen identified 102 KO/PFAM axis–direction contrasts representing 96 terms. Counts by axis were 44 NDMI, 42 nutrients–sulfide, 11 surface-water signal, 5 physicochemistry and 0 vegetation–landscape. Forty-five persisted with gene q ≤ 0.05. Three descriptive examples shown in Figure 3 are below; their individual exact q values and stricter-selection status are not supplied by the summary source.',size=9,spacing=1.1)
b=rd('environment_selected_function_enrichment.tsv')
table(s,['Annotation','Axis / sign','Fold enrichment'],[[r.annotation,'NDMI / negative',f'{r.fold_enrichment:.2f}'] for r in b.itertuples()],widths=[3.8,1.3,1.25],size=8.8)
para(s,'F. Exploratory module enrichments. Each displayed contrast met primary q ≤ 0.10; none remained supported when genes with multiple KO annotations were removed from both selected lists and backgrounds. Module counts are not evidence of complete active pathways.',size=10,keep=True)
b=rd('environment_candidate_modules.tsv')
table(s,['Module','Axis / sign','Genes','KOs','Fold','Primary q','Single-KO q'],[[r.module,r.axis_sign,r.associated_genes,r.distinct_KOs,f'{r.fold_enrichment:.2f}',pnum(r.q_primary),'Ineligible' if pd.isna(r.q_single_KO) else pnum(float(r.q_single_KO))] for r in b.itertuples()],widths=[.7,1.95,.55,.5,.6,.85,1.2],size=8.2)
para(s,'The source reports that only M00155 retained enrichment under the stricter q ≤ 0.05 gene-selection sensitivity. This does not rescue its loss of support in the single-KO analysis. Source document snapshots and table-extraction locations are supplied in Supplementary Data 1. The package contains these archived aggregates, not the full 100,000-gene fits or complete enrichment output; it reproduces the displayed summaries without claiming a new fit or full gene-screen audit.',size=9,spacing=1.1)

newtable(s,'Supplementary Table S9. Reported deep-sediment overlap of component-presence rules.','The archived rule evaluation uses conservative single-KO component evidence, with unresolved assignments retained as unknown. These counts are conditional on a 90-rule catalogue and concern community co-detection at 40 cm.')
table(s,['Quantity','Number'],[['Rules evaluated',90],['Conserved plots at 40 cm',3],['Rules satisfied in all three conserved plots',54],['Degraded plots at 40 cm',3],['Conserved-shared rules also satisfied in all three degraded plots',52]],widths=[5.1,1.25],size=9)
para(s,'Shared rules included components of carbon fixation, nitrogen fixation, phosphate uptake and sulfur transformations. The 52/54 comparison does not mean that 52 complete pathways are active, that every component belongs to one organism, or that all 90 rules are satisfied. The denominator of 54 is the subset shared by all conserved references at the stated depth.',size=10,spacing=1.2)
para(s,'The source is the archived reanalysis paragraph reporting the 40-cm comparison, with its methods specifying single-KO component evidence. Supplementary Data 1 includes all operational rule definitions and the reported aggregate with its exact source location. The complete sample-by-rule evidence matrix is not reproduced, so this particular aggregate is source-verified rather than independently recomputed in this revision.',size=9,spacing=1.1)

figure(s,'Figure_S1_diversity_and_depth');figure(s,'Figure_S2_quantification_sensitivity');figure(s,'Figure_S3_process_details',7.65)

format_review(s, 'supplement')
supppath=OUT/'Mangrove_Restoration_ISME_Supplement.docx';s.save(supppath)
(OUT/'Author_Review_Notes_ES.md').write_text(AUTHOR_NOTES)
(OUT/'bibliography.json').write_text(json.dumps({k:{'number':refno[k],'authors':BIB[k][0],'title':BIB[k][1],'journal':BIB[k][2],'year':BIB[k][3],'volume_pages':BIB[k][4],'identifier':BIB[k][5]} for k in keys},ensure_ascii=False,indent=2))
print(json.dumps(counts));print(mainpath);print(supppath)
