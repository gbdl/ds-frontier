"""One first variation on the full five-dimensional cover and on the wall.
All rms norms use unit measure. The force estimates are computed directly.
Numbers returned are for N/I^2, before the common k^2/D_hom conversion."""
from geometry import *

def force(z):
    P,M,T,W,fit,gs,lo,hi,mean,hb,hw,delta,tail=[z[i] for i in
        ('P','M','T','W','fit','gs','low','high','mean','hb','hw','delta','tail')]
    assert lo>B('.79') and hi<B('1.03')
    # rms of K-1 and of g-1. g=1+f in the bulk. On the wall
    # g=E[K|x]/mean(K). Subtracting a conditional mean is a contraction.
    f=fit/B(5).sqrt()
    K=f+hb+delta
    fw=(f+hw+delta+mean)/(1-mean)
    gb=1+fit
    gw=hi/(1-mean)
    # rms(g/K-1), rms((g/K)^2-1), rms(g^2/K-1)
    jb=(hb+tail+delta)/lo
    jw=(hw+mean*gw)/lo
    jb2=(1+gb/lo)*jb
    jw2=(1+gw/lo)*jw
    tb=f+gb*jb
    tw=fw+gw*jw
    S=P**2*(1+tb)+W**2*(1+tw)
    # rms cap for a unit gradient and cap for the mean of its wall trace
    r=B('.51')
    e=z['short'] # covers +/-2 at the wall by Cauchy-Schwarz
    assert (B('.25')+e**2).sqrt()<r
    twist=T+fit*P
    flux=M+gb*P
    wm=gw*W
    # Delta U, the variation of the numerator of the wrapped square,
    # projected onto the output slots occupied by the background.
    U1=1+r*(2*twist+wm+2*(twist+flux))
    Umean=r*(6*f*P+fw*W)
    # Horizontal wall curl, frame strain, and exp(-b_zz/2).
    # sqrt(2) is the operator norm of the normalized projector.
    H1=B(2).sqrt()*(1+r*(2*twist+3*wm))
    Hmean=B(2).sqrt()*(2*f*P*r+3*W*(e+fw*r))
    # N contains one quarter of each squared norm. At the fit I=1.
    parts=[2*P*(Umean+jb*U1),2*W*(Hmean+jw*H1),
           P**2*r*jb2 + W**2*(e+r*jw2), S*r*K]
    physical=sum(parts)/4
    warp=(P**2*r*tb + W**2*(e+r*tw) + S*r*K)/2
    return physical,warp,[p/4 for p in parts]

if __name__=='__main__':
    a=[force(z) for z in slabs()]
    print('physical, warp',*[max(float(r[i]) for r in a) for i in range(2)])
    print('physical pieces',*[max(float(r[2][i]) for r in a) for i in range(4)])
