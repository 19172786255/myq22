import pandas as pd
import numpy as np
import openpyxl
import math
def workbook(file,title,notes,frames):
    with pd.ExcelWriter(file,engine='xlsxwriter',engine_kwargs={'options':{'strings_to_formulas':False,'strings_to_urls':False}}) as writer:
        w=writer.book
        def fmt(bg,fg='#153650',bold=False,num='General'):
            return w.add_format(dict(bg_color=bg,font_color=fg,bold=bold,num_format=num,valign='vcenter',align='center',font_size=10))
        navy=fmt('#173450','#FFFFFF',True)
        green=fmt('#106762','#FFFFFF',True)
        tab=w.add_worksheet('说明')
        tab.hide_gridlines(2)
        tab.set_column(0,0,23)
        tab.set_column(1,1,108)
        tab.merge_range(0,0,0,1,title,navy)
        tab.set_row(0,34)
        body=w.add_format(dict(text_wrap=True,align='left',indent=1,valign='vcenter',font_color='#123854',bg_color='#EDF5F8'))
        for i,(k,v) in enumerate(notes,1):
            tab.set_row(i,45)
            tab.write(i,0,k,green)
            tab.write(i,1,v,body)
        fmts={(k,num):fmt(bg,bold=k=='Sanqi_CGCG',num=num) for k,bg in [('True','#DCEAF9'),('Dropout','#FCEACA'),('Sanqi_CGCG','#CFEFE3'),(0,'#F1F6F9'),(1,'#FFFFFF')] for num in ['General','0.0000','0.00E+00']}
        for idx,(name,frame) in enumerate(frames.items(),len(notes)+2):
            s=w.add_worksheet(name)
            tab.write_url(idx,0,"internal:'"+name+"'!A1",green,name)
            tab.write(idx,1,f'{len(frame):,} 行',body)
            tab.set_row(idx,23)
            s.freeze_panes(1,min(3,len(frame.columns)-1))
            s.hide_gridlines(2)
            s.set_tab_color('#106762' if idx<=len(notes)+3 else '#3A6688')
            s.set_zoom(85)
            s.set_row(0,30)
            s.set_default_row(19)
            s.autofilter(0,0,len(frame),len(frame.columns)-1)
            s.set_landscape()
            s.fit_to_pages(1,0)
            s.repeat_rows(0)
            for j,c in enumerate(frame):
                s.write(0,j,c,navy)
                width=max(13,len(c.encode('gb18030'))+4)
                if frame[c].dtype==object:width=max(width,min(46,frame[c].astype(str).str.len().max()+4))
                s.set_column(j,j,width)
            mi=list(frame.columns).index('方法') if '方法' in frame else None
            for i,row in enumerate(frame.itertuples(index=False,name=None),1):
                key=row[mi] if mi is not None and row[mi] in ('Sanqi_CGCG','Dropout','True') else i%2
                for j,v in enumerate(row):
                    if pd.isna(v):continue
                    code='General'
                    if isinstance(v,float):code='0.00E+00' if frame.columns[j] in ('FDR','P值') else '0.0000'
                    s.write(i,j,v,fmts[key,code])
    book=openpyxl.load_workbook(file,read_only=True,data_only=True)
    for name,frame in frames.items():
        s=book[name]
        assert s.max_row==len(frame)+1 and s.max_column==len(frame.columns)
        for a,b in zip(s.iter_rows(min_row=2,values_only=True),frame.itertuples(index=False,name=None)):
            for v,u in zip(a,b):
                if pd.isna(u):assert v is None
                elif isinstance(u,str):assert v==u,(name,v,u)
                else:assert math.isclose(v,u,rel_tol=1e-12,abs_tol=1e-14),(name,v,u)
    book.close()
