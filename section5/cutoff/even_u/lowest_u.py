"""Two-sided enclosure in the field units, using the odd H sector.
Does not fit a spectral limit or assume KK mixing is suppressed.
"""
from profiles_u import (B,S,vals,Q,u,R,rate,angles,ell,r3,w1,t,fit,wfpeak,
                      P,Wm,Jerr,majorant)

def enclose(A,C,J,ln,peak,shift,s):
    # Complement of the odd H sector in the trial block.
    even_floor=(A/B('3.5')**2+C-((A/B('3.5')**2-C)**2+
                                      4*(J/B('3.5'))**2).sqrt())/2
    assert even_floor>B('.06')
    # Wall scalar beta at H=0. Exact homogeneous F_bb, including shear.
    assert rate(1,1,-1,-1)<7 and rate(0,1,0,0,1,0,1)<3
    assert rate(0,1,0,0,0,0,B('.5'))<3 and Q*(12*shift).exp()<544000
    ew=rate(3,3,1,1,1,1,2)*shift
    ef=rate(3,3,1,1,3,1,3)*shift
    wall=Q*w1**2/2
    flux=Q*16*r3**2/79966
    shear=(ell/r3*(7*shift).exp()*
           (abs(angles[0])+B('.021')*shift)*
           (abs(angles[1])+B('.021')*shift))
    b0=wall*(-ew).exp()+flux*(-ef).exp()*(1-shear)
    b1=wall*ew.exp()+flux*ef.exp()*(1+shear)
    # Variance factors independent of beta. Mixed and bb estimates for
    # profile degree 1 inherit bounds in xi units. Degree >=2 uses the
    # profile majorant with only beta varying, in original beta units.
    wm1=w1*(3*shift).exp()
    p2=r3*16/79966*(3*shift).exp()
    v=[S([a]) for a in vals]
    v[2]+=(1+fit[0])*p2*t**2
    v[3]+=(1+fit[0])*p2*t**2
    v[5]+=wfpeak[0]*wm1*t
    rad=B('.006')
    rem=544000*majorant(rad,*v,peak)[1]*(s/rad)**2
    scale=R[10][0]
    err=Jerr[0]*b1+2*ln[2]*s/scale**2+2*rem[2]
    mix=u*(ln[1]/scale+2*rem[1]/s)
    dlo,dhi=b0-err,b1+err
    # Symmetry removes ALL warp mixing with the odd system.
    assert C>B('.199') and mix<B('.0000862') and dhi<C
    assert mix**2/(C-dhi)<B('4.1e-8')
    lower=(dlo+C-((dlo-C)**2+4*mix**2).sqrt())/2
    assert lower>B('.01638001') and dhi<B('.01638128')
    print('  beta curvature error, beta-chi mixed norm',float(err),float(mix))
    print('  odd-sector curvature bracket',float(lower),float(dhi))
    return lower,dhi
