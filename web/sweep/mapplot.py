"""Render the six precomputed NEOWISE difference maps with one color scale."""
from pathlib import Path
import json
def stamps(path):
    items=json.loads(Path(path).read_text())['maps']
    out=['<figure class="mt-4 mb-5 max-w-[620px]"><div class="grid grid-cols-[18px_repeat(3,minmax(0,1fr))] sm:grid-cols-[40px_repeat(3,minmax(0,1fr))] items-center gap-1 sm:gap-3 text-sm"><span></span>']
    for title in ('Mar 2016','Sep 2016','Mar 2017'):
        out.append('<span class="text-center text-xs sm:text-sm">'+title+'</span>')
    for star in ('A','B'):
        out.append('<span class="text-white text-lg">'+star+'</span>')
        group=[e for e in items if e['star']==star]
        assert [e['frame'] for e in group]==['69037a_83','75189b_179','80194a_108']
        for e in group:
            grid=e['grid']
            assert len(grid)==33 and all(len(r)==33 for r in grid)
            out.append(f'<svg role="img" aria-label="W1 difference grid on {star} in frame {e["frame"]}" class="w-full aspect-square" viewBox="0 0 33 33" shape-rendering="crispEdges">')
            groups={}
            for j,row in enumerate(grid):
                for i,value in enumerate(row):
                    if value==None:
                        color='#70737c'
                    else:
                        t=round(64*min(1,abs(value)/.36))/64
                        rgb=[round(a*(1-t)+b*t) for a,b in zip((18,28,44), (219,254,145) if value>=0 else (249,135,100))]
                        color='#%02x%02x%02x'%tuple(rgb)
                    groups[color]=groups.get(color,'')+f'M{i} {j}h1v1h-1Z'
            for color,d in groups.items():
                out.append(f'<path fill="{color}" d="{d}"/>')
            out.append('</svg>')
    out.append('''</div>
<figcaption class="mt-3 text-sm leading-relaxed text-[#b6c6db]">
<span class="text-[#d5f59e]">Green · less light</span> &nbsp; <span class="text-[#fa987c]">Orange · more light</span> &nbsp; Gray · missing data<br>
The same three exposures, compared pixel by pixel with nearby dates. Each square covers about 22 arcseconds with north up. Color runs to ±36% of each star’s own reference peak. Each detector pixel spans four grid steps. Only 76% of A’s central disk had usable coverage in the last image.
</figcaption></figure>''')
    return ''.join(out)
