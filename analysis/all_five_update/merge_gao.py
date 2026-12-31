from pathlib import Path
import csv
R=Path(__file__).resolve().parent
for item in ['stocks','changes']:
    allrows=[];seen=set()
    for i in range(1,6):
        with (R/f'Gao_SSP{i}_{item}.csv').open() as f:
            for row in csv.DictReader(f):
                key=tuple(row[k] for k in ['scenario','year','subregion']) if item=='stocks' else tuple(row[k] for k in ['scenario','start','end','subregion'])
                if key in seen:continue
                seen.add(key);allrows.append(row)
    with (R/f'Gao_All_SSP_{item}.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=allrows[0]);w.writeheader();w.writerows(allrows)
