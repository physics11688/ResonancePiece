"""Open pitch and tuning shift of designs against bach15 (cents); lin only. pitch15.py NAME... [HORN=refT2]"""
import sys,os,json,lab as L
N=sys.argv[1:];h=os.environ.get('HORN','refT2');T=lambda n:(L.lin(json.load(open(L.CW+'/%s.json'%n))['mp'],h,keys=[0])[0]+L.M.C3D+.5*L.M.POFF)[0];b=T('bach15')
for n in['bach15']+N:t=T(n);print(h,'%-14s'%n,'open 2 3 4 5 6 8 9 10',(t-t[1:5].mean())[:8].round().astype(int),'shift %+.0f'%(t[1:5].mean()-b[1:5].mean()))
