# 앱에서 실제로 쓰는 글자만 담은 글꼴 부분집합을 만든다
import glob, subprocess, sys, os, hashlib
from fontTools.ttLib import TTFont
def rename(p, fam, w):
    # 'Plex'는 OFL의 예약 글꼴 이름이라 수정본에는 다른 이름을 쓴다
    f=TTFont(p); n=f['name']; ps=fam.replace(' ','')+'-'+w; sub={'Regular':'Regular','SemiBold':'SemiBold','Bold':'Bold'}[w]
    n.names=[r for r in n.names if r.nameID in (0,7,8,9,11,13,14)]
    for i,v in {1:fam if w!='SemiBold' else fam+' SemiBold',2:sub if w!='SemiBold' else 'Regular',3:ps+';subset',4:fam+' '+w,5:'Version 1.0; subset of IBM Plex Sans',6:ps,16:fam,17:sub}.items(): n.setName(v,i,3,1,0x409)
    if 'CFF ' in f:
        c=f['CFF '].cff; c.fontNames=[ps]; t=c.topDictIndex[0]; t.FullName=fam+' '+w; t.FamilyName=fam
    f.flavor='woff2'; f.save(p)
root='node_modules/@ibm/'; out='build/fonts'; os.makedirs(out, exist_ok=True)
txt=set(chr(c) for c in range(0x20,0x7f))|set('−×·°′″≈≤≥≠±→←↑↓∞√∂∑∫∝½⅓⅔¼¾²³¹⁰⁴⁵⁶⁷⁸⁹₀₁₂₃₄₅₆₇₈₉–—…“”‘’%‰Å')
for f in glob.glob('src/**/*.js',recursive=True)+['src/index.html']: txt|=set(open(f,encoding='utf8').read())
s=''.join(sorted(txt)); h=hashlib.md5(s.encode()).hexdigest(); stamp=out+'/stamp'
if os.path.exists(stamp) and open(stamp).read()==h: print('fonts cached'); sys.exit()
open('build/chars.txt','w',encoding='utf8').write(s)
for w in ['Regular','SemiBold','Bold']:
    for fam,src,name in [('kr',root+f'plex-sans-kr/fonts/complete/woff2/hinted/IBMPlexSansKR-{w}.woff2','kr'),('gr',root+f'plex-sans/fonts/complete/woff2/IBMPlexSans-{w}.woff2','gr')]:
        o=f'{out}/{name}-{w}.woff2'; subprocess.run(['pyftsubset',src,'--text-file=build/chars.txt',f'--output-file={o}','--flavor=woff2','--layout-features=kern,liga,tnum,lnum','--no-hinting','--desubroutinize'],check=True); rename(o, 'Sadari Sans KR' if fam=='kr' else 'Sadari Sans', w); print(o,os.path.getsize(o)//1024,'KB')
open(stamp,'w').write(h)
