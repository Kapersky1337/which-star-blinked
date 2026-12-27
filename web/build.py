from pathlib import Path
import json,base64,subprocess,os
node=Path('.').resolve()
deps=node/'node_modules'
tools=deps/'.bin'
def b64(p):return base64.b64encode(p.read_bytes()).decode('ascii')
subprocess.run([tools/'tsc','--strict','--noEmit','--target','ES2022','--module','ESNext','--moduleResolution','bundler','blink.ts'],check=True)
script=subprocess.check_output([tools/'esbuild','blink.ts','--bundle','--target=es2022','--minify'],text=True)
folder=os.path.relpath(Path.cwd(),node)
sheet=f'@import "tailwindcss" source(none); @source "{folder}/base.html"; @source "{folder}/blink.ts"; @source "{folder}/build.py";'
styles=subprocess.check_output([tools/'tailwindcss','-i','-','--minify'],cwd=node,input=sheet,text=True)
fonts=[("DM","@fontsource-variable/dm-sans","dm-sans-latin-wght-normal","100 900","normal"),("IS","@fontsource/instrument-serif","instrument-serif-latin-400-normal","400","normal"),("IS","@fontsource/instrument-serif","instrument-serif-latin-400-italic","400","italic")]
for family,folder,file,weight,style in fonts:
    rawfont=b64(deps/folder/'files'/(file+'.woff2'))
    styles+=f'@font-face{{font-family:{family};font-weight:{weight};font-style:{style};font-display:swap;src:url(data:font/woff2;base64,{rawfont}) format("woff2")}}'
for folder in sorted(set(f[1] for f in fonts)):styles+='/*'+(deps/folder/'LICENSE').read_text()+'*/'
content=Path('base.html').read_text().replace('__STYLE__',styles).replace('__SCRIPT__',script).replace('__JSON__',Path('../research/frames/visits.json').read_text())
assert chr(8212) not in content
Path('../index.html').write_text(content)
