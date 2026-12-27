"""Optional reconstruction from the companion catalog analysis."""
import sys
import csv
from collections import defaultdict
frames = defaultdict(dict)
for row in csv.DictReader(open(sys.argv[1])):
    if row['band']=='W1' and row['release']=='neo' and row['visit'] in ('9','11','12'):
        frames[row['frame']][row['star']]=row
with open(sys.argv[2],'w') as out:
    f=csv.writer(out,lineterminator='\n')
    f.writerow(['visit','frame','role','btjd','offset_hours','b_catalog_pass'])
    for frame, rows in frames.items():
        if 'A' not in rows:
            continue
        x=rows['A']
        event=frame in ('69037a_83','75189b_179','80194a_108')
        if event or x['window']=='off' and all(r in rows and rows[r]['passed']=='1' for r in 'ABCD'):
            f.writerow([x['visit'],frame,x['window'],'%.8f'%float(x['btjd']),'%.5f'%float(x['hours']),rows['B']['passed']])
