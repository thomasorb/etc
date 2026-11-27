"""Modele simple de vitesse de releve par niche (SNR=5 sur chaque raie requise)."""
import numpy as np, json
h=6.626e-27; c=2.998e17  # c en nm/s
R_PH_PER_R = lambda lam: 1e6/(4*np.pi)/ (206265.**2) * 1e4   # ph/s/m2/arcsec2 pour 1 R (independant de lambda)
def sky_ph(lam):
    # continuum de ciel sombre (AB mag/arcsec2) -> ph/s/m2/nm/arcsec2
    ab=np.interp(lam,[372,486,500,656,672,700],[22.0,21.9,21.8,21.0,20.9,20.8])
    fnu=10**(-0.4*(ab+48.6))           # erg/s/cm2/Hz
    flam=fnu*c/lam**2                   # erg/s/cm2/nm
    return flam/(h*c/lam)*1e4           # ph/s/m2/nm
OH=lambda lam: 1.3 if lam>600 else 1.0
LINES={'OII':3727.,'Hb':4861.,'OIII':5007.,'Ha':6563.,'NII':6583.,'SII':6731.}
LAM={k:v/10 for k,v in LINES.items()}
# groupes de raies -> (centre nm, etendue intrinseque nm)
GROUPS={'OII':(372.7,0.3),'Hb':(486.1,0.0),'OIII':(498.0,4.8),'HaNII':(656.6,3.6),'SII':(672.4,1.44)}
LINE2GROUP={'OII':'OII','Hb':'Hb','OIII':'OIII','Ha':'HaNII','NII':'HaNII','SII':'SII'}
SITELLE_F={'SN1':(374.5,23.,['OII']),'SN2':(497.5,31.,['Hb','OIII']),'SN3':(666.,38.,['HaNII','SII'])}
def band(g,v):  # largeur de bande etroite (nm) pour vitesse +-v km/s
    lam,span=GROUPS[g]; return span+2*lam*v/3e5+1.0
def EM_cc(lam):  # coins de cube lambda/20 + 0,5"
    return np.interp(lam,[372,400,450,500,656,800],[0.45,0.49,0.56,0.63,0.77,0.83])
def t_snr(snr,L,N,rnvar_rate=0.0):
    # SNR = L t / sqrt(N t + rn)  -> on resout avec rn proportionnel a nframes (constant total)
    return snr**2*(N)/L**2 + (0 if rnvar_rate==0 else None)
def solve_t(snr,L,N,rn_total):
    # L^2 t^2 - snr^2 N t - snr^2 rn_total = 0
    a=L**2; b=-snr**2*N; cc=-snr**2*rn_total
    return (-b+np.sqrt(b*b-4*a*cc))/(2*a)
def fts_time(niche,inst,elem):
    """temps (s) par pointe pour atteindre SNR sur toutes les raies requises"""
    om=elem**2; Rr=R_PH_PER_R(0); snr=niche['snr']
    lines=niche['lines']; ratios=niche['ratios']; SB=niche['Ha']
    groups=sorted(set(LINE2GROUP[l] for l in lines))
    A,eta,F2=inst['A'],inst['eta'],inst['F2']
    EMf=inst['EM']
    if inst['mode']=='multi':
        # une pose : ciel de toutes les bandes + flux de toutes les raies du cube
        S=sum(sky_ph(GROUPS[g][0])*band(g,niche['v'])*OH(GROUPS[g][0]) for g in groups)*A*eta*om
        Lall=sum(SB*ratios[l]*Rr*A*eta*om for l in ratios if LINE2GROUP[l] in groups)
        ts=[]
        for l in lines:
            L=SB*ratios[l]*Rr*A*eta*om*EMf(LAM[l])
            ts.append(snr**2*F2*(S+Lall)/L**2)
        return max(ts), 1
    else:  # SITELLE : un cube par filtre
        tot=0; ncubes=0
        for f,(lc,B,gs) in SITELLE_F.items():
            sel=[l for l in lines if LINE2GROUP[l] in gs]
            if not sel: continue
            ncubes+=1
            S=sky_ph(lc)*B*OH(lc)*A*eta*om
            Lall=sum(SB*ratios[l]*Rr*A*eta*om for l in ratios if LINE2GROUP[l] in gs)
            R = 5000 if f=='SN3' else 1000
            nfr=2*R*B/lc
            npix=om/inst['pix']**2*2
            rn_tot=nfr*npix*inst['rn']**2
            ts=[solve_t(snr,SB*ratios[l]*Rr*A*eta*om*0.9,F2*(S+Lall),rn_tot) for l in sel]
            tot+=max(ts)
        return tot, ncubes
def lvm_time(niche,elem=35.3):
    A=np.pi/4*0.161**2; eta=0.25; om=np.pi*(elem/2)**2; Rr=R_PH_PER_R(0); snr=niche['snr']
    ts=[]
    for l in niche['lines']:
        lam=LAM[l]; L=niche['Ha']*niche['ratios'][l]*Rr*A*eta*om
        S=sky_ph(lam)*OH(lam)*lam/4000*1.5*A*eta*om
        ts.append(solve_t(snr,L,L+S,0)*(1+12*9/900/(L+S)))
    return max(ts)
def dslm_time(niche,elem):
    avail={'Ha','NII','OIII'}
    if not set(niche['lines'])<=avail: return None
    A=40*np.pi/4*0.143**2; eta=0.45; om=elem**2; Rr=R_PH_PER_R(0); snr=niche['snr']; ts=[]
    for l in niche['lines']:
        lam=LAM[l]; L=niche['Ha']*niche['ratios'][l]*Rr*A*eta*om
        S=sky_ph(lam)*0.8*1.2*1.1*OH(lam)*A*eta*om
        npix=om/2.4**2*40
        ts.append(solve_t(snr,L,L+S,npix*4.5**2*  1))  # ~1 lecture par 1800 s : approx
    return max(ts)
tel=lambda D,o: np.pi/4*D**2*(1-o**2)
INST={
 'SITELLE (CCD)':dict(A=8.16,eta=0.35,F2=1,EM=lambda l:0.9,mode='seq',pix=1.28,rn=3.0,field=11/60,ovh=900,nights=20),
 'SITELLE + EMCCD':dict(A=8.16*0.92,eta=0.35,F2=2,EM=lambda l:0.9,mode='seq',pix=0.32,rn=0.0,field=11/60,ovh=300,nights=20),
 'THÉSÉE 12′':dict(A=tel(1.6,0.35),eta=0.35,F2=2,EM=lambda l:0.9,mode='multi',field=12/60,ovh=300,nights=35),
 'Compact B ×1':dict(A=tel(0.70,0.47),eta=0.33,F2=2,EM=EM_cc,mode='multi',field=28.7/60,ovh=300,nights=100),
}
NICHES={
 '1. Restes de supernova (Cygnus Loop)':dict(area=7.5,Ha=20,v=500,snr=5,lines=['Ha','NII','SII','OIII','Hb'],
     ratios={'Ha':1,'NII':0.5,'SII':0.6,'OIII':1.0,'Hb':0.3,'OII':1.5}),
 '2. HII du nord (W4/W5)':dict(area=3.0,Ha=50,v=300,snr=5,lines=['Ha','NII','SII','OIII','Hb'],
     ratios={'Ha':1,'NII':0.35,'SII':0.15,'OIII':0.5,'Hb':0.3,'OII':0.8}),
 '3. Anneau WR (NGC 6888)':dict(area=0.06,Ha=30,v=300,snr=5,lines=['Ha','NII','OIII','Hb'],
     ratios={'Ha':1,'NII':1.0,'SII':0.2,'OIII':0.5,'Hb':0.3,'OII':1}),
 '4. M33 disque entier':dict(area=0.8,Ha=10,v=300,snr=5,lines=['Ha','NII','SII','OIII','Hb','OII'],
     ratios={'Ha':1,'NII':0.3,'SII':0.3,'OIII':0.5,'Hb':0.3,'OII':1.0}),
 '5. DIG extraplanaire (NGC 891)':dict(area=0.05,Ha=3,v=300,snr=5,lines=['Ha','NII','SII'],
     ratios={'Ha':1,'NII':0.5,'SII':0.4,'OIII':0.1,'Hb':0.3,'OII':1}),
 '6. Queues en amas (Virgo)':dict(area=0.2,Ha=1,v=300,snr=5,lines=['Ha','NII'],
     ratios={'Ha':1,'NII':0.4,'SII':0.3,'OIII':0.1,'Hb':0.3,'OII':1}),
}
def total(niche,name,inst,elem):
    t,nc=fts_time(niche,inst,elem)
    npt=max(1,int(np.ceil(niche['area']/inst['field']**2)))
    return npt*(t+nc*inst['ovh'])/3600, npt, nc
res={}
for nn,n in NICHES.items():
    row={}
    for k,i in INST.items():
        for elem,tag in [(3,'3″'),(35.3,'35″')]:
            row[(k,tag)]=total(n,nn,i,elem)
    hB,npB,_=row[('Compact B ×1','3″')]
    row[('Compact 4×B','3″')]=(hB/4,npB,1)
    hB35,_,_=row[('Compact B ×1','35″')]; row[('Compact 4×B','35″')]=(hB35/4,0,1)
    tl=lvm_time(n); nl=max(1,int(np.ceil(n['area']/0.16)))
    row[('LVM','35″')]=(nl*(max(tl,900)+120)/3600,nl,1)
    td=dslm_time(n,3)
    row[('DSLM','3″')]=None if td is None else (max(1,int(np.ceil(n['area']/1.6)))*(td+300)/3600,1,1)
    res[nn]=row
    print('\n'+nn)
    for k,v in row.items():
        if v is None: print(f'  {k[0]:18s} {k[1]:4s}  raies manquantes'); continue
        print(f'  {k[0]:18s} {k[1]:4s} {v[0]:10.2f} h  pointés={v[1]} cubes={v[2]}')
# (seul changement : sortie a cote du script au lieu de /tmp/niches/res.json)
import pathlib
json.dump({nn:{f'{a}|{b}':(None if v is None else v[0]) for (a,b),v in r.items()} for nn,r in res.items()},open(pathlib.Path(__file__).with_name('res_simple.json'),'w'),ensure_ascii=False,indent=1)
