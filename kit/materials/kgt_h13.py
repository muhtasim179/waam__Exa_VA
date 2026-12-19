"""Multicomponent KGT (linear superposition, Kurz-Giovanola-Trivedi 1986 / Hariharan et al. 2023 Eqs 4-7)
for the primary delta-ferrite dendrite tip of H13, then fits to ExaCA growth-law forms."""
import numpy as np, json, sys
from scipy.optimize import brentq, curve_fit
from scipy.special import exp1

def iv(P):  # Ivantsov function, stable for large P
    P=np.asarray(P,float)
    return np.where(P<50, P*np.exp(np.minimum(P,50))*exp1(P), 1-1/P+2/P**2)

# ---- inputs: (C0 wt%, m K/wt%, k, D m2/s, source)
def params(DC=2e-8, Dsub=5e-9, include_V=True):
    p = {
      'C' : (0.40, -85.82, 0.1901, DC,   'Thermo-Calc FEDEMO (this work)'),
      'Cr': (5.00, -1.718, 0.9021, Dsub, 'Thermo-Calc FEDEMO (this work)'),
      'Mo': (1.30, -2.6126,0.723,  Dsub, 'Hariharan et al. 2023, TCFE11, delta'),
      'Si': (1.00, -12.563,0.672,  Dsub, 'Hariharan et al. 2023, TCFE11, delta'),
      'Mn': (0.35, -5.2131,0.718,  Dsub, 'Hariharan et al. 2023, TCFE11, delta'),
    }
    if include_V:
        p['V'] = (1.00, -2.0, 0.95, Dsub, 'assumed (no source): sensitivity')
    return p
GAMMA = 1.0e-7       # K m, delta, Hariharan et al. 2023 Table 2
SIG = 1/(4*np.pi**2) # marginal stability

def tip(V, p, G=0.0, Gamma=GAMMA):
    el=list(p.values())
    def resid(lnR):
        R=np.exp(lnR); X=0.0
        for C0,m,k,D,_ in el:
            Pe=V*R/(2*D); Cl=C0/(1-(1-k)*iv(Pe))
            xi=1-2*k/(2*k-1+np.sqrt(1+(2*np.pi/Pe)**2))
            X+= 2*m*Pe*(1-k)*Cl*xi        # Hariharan Eq 6 (m<0)
        return 4*np.pi**2*Gamma/R**2 + X/R + G
    lnR=brentq(resid, np.log(1e-10), np.log(1e-4))
    R=np.exp(lnR); dTs=0.0
    for C0,m,k,D,_ in el:
        Pe=V*R/(2*D); Cl=C0/(1-(1-k)*iv(Pe)); dTs+= -m*(Cl-C0)
    return dTs+2*Gamma/R, R, dTs

def curve(p, Vs, G=0.0):
    out=np.array([tip(V,p,G) for V in Vs]); return out[:,0], out[:,1]

if __name__=='__main__':
    Vs=np.logspace(-5,np.log10(0.5),300)
    base=params()
    dT,R=curve(base,Vs)
    # contributions at WAAM speeds
    print('V(m/s)   dT(K)   R(um)   [base: D_C=2e-8, V assumed]')
    for V in [1e-3,5e-3,8.3e-3,1.17e-2,2e-2,5e-2,1e-1]:
        d,r,s=tip(V,base); print(f'{V:8.4f} {d:7.2f} {r*1e6:7.3f}')
    # sensitivities at 0.0083 m/s
    print('\nSensitivity at V = 8.3 mm/s:')
    for lab,pp in [('base',base),('no V',params(include_V=False)),('D_C=5e-9 (Hariharan)',params(DC=5e-9)),
                   ('D_sub=3e-9',params(Dsub=3e-9))]:
        print(f'  {lab:22s} dT = {tip(8.3e-3,pp)[0]:.2f} K')
    pC={'C':base['C']}; print(f'  {"carbon only":22s} dT = {tip(8.3e-3,pC)[0]:.2f} K')
    print(f'  {"G=1e5 K/m":22s} dT = {tip(8.3e-3,base,G=1e5)[0]:.2f} K')
    # liquidus check
    TL=1770.01+sum(m*C0 for k_,(C0,m,k,D,s) in base.items() if k_ not in ('C','Cr'))
    print(f'\nLiquidus, Fe-Cr-C 1770.01 K + linear Mo/Si/Mn/V: {TL:.1f} K  (Ou: 1725 K)')
    np.savetxt('./kgt_curve.txt', np.c_[Vs,dT,R], header='V_m_s dT_K R_m', fmt='%.6e')
    # ---- fits over the range ExaCA will see in WAAM: V <= 0.1 m/s
    msk=Vs<=0.1; x=dT[msk]; y=Vs[msk]
    cub=lambda t,A,B,C: A*t**3+B*t**2+C*t
    pc,_=curve_fit(cub,x,y,p0=[1e-7,1e-5,1e-4], sigma=y, absolute_sigma=False)
    pw=lambda t,A,B: A*t**B
    pp,_=curve_fit(pw,x,y,p0=[1e-5,2.5], sigma=y)
    def err(f,par,lo,hi):
        s=(Vs>=lo)&(Vs<=hi); return np.max(np.abs(f(dT[s],*par)/Vs[s]-1))*100
    print('\nFit (V <= 0.1 m/s, relative-error weighted):')
    print('  cubic  A=%.5e B=%.5e C=%.5e' % tuple(pc), ' max err 1-20 mm/s: %.1f%%' % err(cub,pc,1e-3,2e-2))
    print('  power  A=%.5e B=%.4f' % tuple(pp), '            max err 1-20 mm/s: %.1f%%' % err(pw,pp,1e-3,2e-2))
    print('  power  max err 0.1-100 mm/s: %.1f%%' % err(pw,pp,1e-4,0.1), ' cubic: %.1f%%' % err(cub,pc,1e-4,0.1))
    json.dump({'pc':list(pc),'pp':list(pp)}, open('./fits.json','w'))
