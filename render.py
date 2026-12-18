"""Optional typesetting from proof Markdown."""
from pathlib import Path
import re,subprocess
parts=['intro','split','high','planes','low','low_signs','spread']
pages=[]
for key in parts:
    p=Path(key+'.md').read_text()
    p=re.sub(r'\[([^\]]+\.py)\]\([a-z_]+\.py\)',r'**\1**',p)
    for k in parts:
        p=p.replace(']('+k+'.md)','](#'+k+')')
    title,rest=p.split('\n',1)
    if key=='split':
        rest=rest.replace('## Integer certificate','\\clearpage\n\n## Integer certificate')
    if key=='high':
        rest=rest.replace('## Ranges','\\clearpage\n\n## Ranges')
    if key=='low':
        rest=rest.replace('## The sextic', '\\clearpage\n\n## The sextic')
    if key=='low_signs':
        rest=rest.replace('## Target', '\\clearpage\n\n## Target')
    pages.append(title+' {#'+key+'}\n'+rest)
Path("submission").mkdir(exist_ok=True)
subprocess.run(['pandoc','-f','markdown','-o','submission/proof.pdf','-H','layout.tex',
 '-V','geometry:margin=20mm','-V','papersize:a4','-V','fontsize=10pt',
 '-V','colorlinks=true','-V','fontfamily:newtxtext'],input='\n\n\\clearpage\n\n'.join(pages),text=True,check=True)
