"""Exploratory annotation screens. Freeze IDs, never infer a complete pathway from a name."""
import re
from pathlib import Path
import sys

KO = {
    'compatible_solutes': r'osmoprotectant|osmoregulat|mannosylglycerate|ectoine|trehalose|betaine.*transport|choline.*transport|betaine.aldehyde dehydrogenase',
    'ion_balance': r'Na\+.*H\+.*antiport|sodium.*antiport|potassium.*(transport|uptake|channel)|mechanosensitive channel|cation.proton antiport',
    'transport': r'transport(er| system)|permease|symporter|antiporter|exporter|importer|PTS system|phosphotransferase system',
    'signalling': r'two.component system|histidine kinase|response regulator|c.di.GMP|diguanylate cyclase|histidine phosphotransfer',
    'transcription': r'transcriptional regulator|transcription regulator|sigma factor|transcriptional activator|transcriptional repressor',
    'stress': r'heat shock|cold shock|superoxide dismutase|catalase|peroxiredoxin|thioredoxin reductase|universal stress protein|alkyl hydroperoxide reductase',
    'motility': r'chemotaxis|flagell(ar|in|um)|methyl.accepting chemotaxis|twitching motility',
    'respiration': r'cytochrome.*oxidase subunit|quinol.*oxidase subunit|NADH.*quinone oxidoreductase subunit|quinol.*cytochrome c reductase|succinate dehydrogenase.*subunit',
    'glycan_processing': r'xylanase|cellulase|pect(in|ate).*lyase|polygalacturonase|glucanase|mannanase|chitinase|arabinofuranosidase|xylosidase|glucosidase|starch.binding outer membrane',
    'PTS_EII': r'PTS system EII',
    'acyl_carnitine': r'carnitine O.acetyltransferase|carnitine 3.dehydrogenase|acyl.CoA dehydrogenase',
}
PFAM = {
    'compatible_solutes': r'^(BCCT|OpuAC|Pro_dh_osm|Ectoine|Trehalose_PPase)',
    'ion_balance': r'^(K_trans|Kdp|TrkH|Na_H_Exchanger|Na_H_antiport|MS_channel|MscS|MscL)',
    'transport': r'^(ABC_tran|BPD_transp|MFS_|SBP_bac|TonB_dep_Rec|PTS_|AA_permease|Sugar_tr|Na_sulph_symp|Ureide_permease|BCCT)',
    'signalling': r'^(HisKA|HATPase_c|Response_reg|Hpt$|GGDEF|EAL$|HD.GYP|HAMP$)',
    'transcription': r'^(Sigma70|Sigma54|GerE$|HTH_|TetR_N|LysR_substrate|GntR|MarR|MerR|AraC_binding)',
    'stress': r'^(HSP|HSP70|CSD$|Sod_Fe|Sod_Cu|Catalase|AhpC|Usp$|HtpG)',
    'motility': r'^(Flagell|CheW|CheR|CheB|MCPsignal|MotA_ExbB)',
    'respiration': r'^(Cytochrome_CBB3|Cytochrom_B|COX[123]|NADHdh|Oxidored_q|Cyt_bd|Succ_DH)',
    'glycan_processing': r'^(SusD|Glyco_hydro|Pectate_lyase|Polysacc_lyase|Cellulase|Chitinase)',
    'PTS_EII': r'^PTS_.*(?:II|EI)',
    'acyl_carnitine': r'^(Carn_acyltransf|Acyl.CoA_dh)',
}

if __name__ == '__main__':
    import pandas as pd
    import hashlib
    src = Path(sys.argv[1])
    assert hashlib.sha256(src.read_bytes()).hexdigest() == '53fc64407610c228cc65288fb5bfc5efbd0f834ed1aace1672444232d42052af'
    names = dict(line.rstrip().split('\t',1) for line in src.read_text().splitlines() if '\t' in line)
    f = pd.read_csv(sys.argv[2],sep='\t',keep_default_na=False)
    rows = []
    for layer, ident in f[['layer','id']].sort_values(['layer','id']).values:
        name = names.get(ident,'') if layer=='KO' else ident
        terms = KO if layer=='KO' else PFAM
        matches = [k for k,s in terms.items() if re.search(s,name,re.I)]
        if not name or matches:
            rows.append([layer,ident,'|'.join(matches) if name else 'no_label'])
    pd.DataFrame(rows,columns=['layer','id','screens']).to_csv(sys.argv[3],sep='\t',index=False,mode='x')
