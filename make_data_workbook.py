"""Export the released numerical CSV tables and audit summaries to an indexed Excel workbook."""
from pathlib import Path
import csv
from openpyxl import Workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter as col
R=Path(__file__).resolve().parent
(R/'Submission').mkdir(exist_ok=True)
wb=Workbook(write_only=True)
paths=sorted((R/'tables').glob('*.csv'))+sorted((R/'audit').glob('*.csv'))+sorted((R/'national_benchmark').glob('*.csv'))
paths+=sorted((R/'review').glob('*.csv'))
titles={}
idx=wb.create_sheet('Index');idx.freeze_panes='A2'
for j,k in enumerate([36,58,14,60],1):idx.column_dimensions[col(j)].width=k
idx.append(['Worksheet','CSV source','Rows','Notes'])
def cell_value(key,s):
 if s=='':return None
 if key in ['code','forcing','from_code','to_code','class_code']:return s
 try:return int(s)
 except ValueError:
  try:return float(s)
  except ValueError:return s
for file in paths:
 s=file.stem[:31];base=s;i=1
 while s.lower() in titles:
  i+=1;s=base[:27]+'_'+str(i)
 titles[s.lower()]=file
 w=wb.create_sheet(s);w.freeze_panes='A2'
 with file.open(newline='',encoding='utf-8-sig') as f:
  rd=csv.reader(f);header=next(rd);row=[]
  for i,key in enumerate(header,1):w.column_dimensions[col(i)].width=max(len(key)+4,18,55 if key in ["article_location","source","quantity","filter_or_order","source_url","note"] else 95 if key.startswith("values_default") else 0)
  for h in header:
   c=WriteOnlyCell(w,value=h);c.font=Font(name='Calibri',size=11,color='FFFFFF',bold=True);c.fill=PatternFill('solid',fgColor='244957');row.append(c)
  w.append(row);n=0
  for r in rd:w.append([cell_value(k,v) for k,v in zip(header,r)]);n+=1
  w.auto_filter.ref=f'A1:{col(len(header))}{n+1}'
  idx.append([s,str(file.relative_to(R)),n,'Authoritative exact numeric CSV retained separately.'])
wb.save(R/'Submission'/'Analysis_and_sensitivity_tables.xlsx')
print('Workbook sheets',len(paths)+1)
