"""Render the editable paper figures from the supplied numerical data (pandas, numpy, reportlab)."""
from pathlib import Path
import math
import pandas as pd
import numpy as np
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
import reportlab
HERE=Path(__file__).resolve().parent
D=HERE/'data'; OUT=HERE.parent/'figures'; OUT.mkdir(exist_ok=True)
for name,mac,bundle in [('Reg','Arial.ttf','Vera.ttf'),('Bold','Arial Bold.ttf','VeraBd.ttf')]:
    path=Path('/System/Library/Fonts/Supplemental')/mac
    pdfmetrics.registerFont(TTFont(name,str(path if path.exists() else Path(reportlab.__file__).parent/'fonts'/bundle)))
INK='#000000'; GRID='#dde4e7'; LIGHT='#f0f4f5'; TEAL='#37866e'; BLUE='#548baf'; ORANGE='#b78234'; PURP='#ad7595'; GRAY='#697b85'; BLACK='#263840'; GOLD='#b67d23'
OS='Family-count OmitSource'; NM='SourceID-NMF'; FE='Standard FEAST'; ST='SourceTracker'; RAW='Initial fit'
methods=[OS,NM,FE,ST]; labels={OS:'OmitSource',NM:NM,FE:'FEAST',ST:ST,RAW:RAW}
colors={OS:TEAL,NM:ORANGE,FE:BLUE,ST:PURP,RAW:GRAY}; symbols={OS:'circle',NM:'square',FE:'triangle',ST:'diamond',RAW:'open'}
W=510
def begin(file,height,title):
 global c,H
 H=height;c=Canvas(str(OUT/file),pagesize=(W,H),pageCompression=1,invariant=1);c.setTitle(title);c.setCreator('OmitSource figure source')
def txt(x,y,s,size=8,font='Reg',align='left'):
 c.setFillColor(HexColor(INK));c.setFont(font,size*1.13)
 {'left':c.drawString,'right':c.drawRightString,'center':c.drawCentredString}[align](x,H-y,str(s))
def ln(x1,y1,x2,y2,color=GRID,width=.55,dash=None):
 c.saveState();c.setStrokeColor(HexColor(color));c.setLineWidth(width)
 if dash:c.setDash(dash)
 c.line(x1,H-y1,x2,H-y2);c.restoreState()
def poly(pts,stroke,fill=None,width=1):
 p=c.beginPath();p.moveTo(pts[0][0],H-pts[0][1])
 for x,y in pts[1:]:p.lineTo(x,H-y)
 p.close();c.setStrokeColor(HexColor(stroke));c.setLineWidth(width)
 if fill:c.setFillColor(HexColor(fill))
 c.drawPath(p,fill=int(fill is not None),stroke=1)
def mark(x,y,col,shape='circle',r=2.65):
 c.setStrokeColor(HexColor(col));c.setFillColor(HexColor('#ffffff' if shape=='open' else col));c.setLineWidth(.95)
 if shape in ('circle','open'):c.circle(x,H-y,r,fill=1,stroke=1)
 elif shape=='square':c.rect(x-r*.89,H-y-r*.89,1.78*r,1.78*r,stroke=0,fill=1)
 elif shape=='diamond':poly([(x-r*1.15,y),(x,y-r*1.15),(x+r*1.15,y),(x,y+r*1.15)],col,col,.55)
 else:poly([(x,y-r*1.13),(x-r*1.08,y+r*.83),(x+r*1.08,y+r*.83)],col,col,.55)
def rect(x,y,w,h,fill):
 c.setFillColor(HexColor(fill));c.rect(x,H-y-h,w,h,stroke=0,fill=1)
def head(x,y,l,s):
 txt(x,y,l,11,'Bold');txt(x+16,y,s,9.4,'Bold')
def leg(x,y,items,space=0):
 for label,col,sh in items:
  mark(x,y-2.2,col,sh,2.65);txt(x+7,y,label,7.65);x+=pdfmetrics.stringWidth(label,'Reg',7.65)+20+space
def ml(x,y):
 leg(x,y,[(labels[m],colors[m],symbols[m]) for m in methods],9)
class Ax:
 def __init__(self,x,y,w,h,xlim,ylim,xt,yt,xlab='',ylab='',xl=None,yl=None):
  self.x=x;self.y=y;self.w=w;self.h=h;self.xlim=xlim;self.ylim=ylim
  for i,v in enumerate(yt):
   yp=self.Y(v);ln(x,yp,x+w,yp);txt(x-5,yp+2.5,(yl[i] if yl else f'{v:g}'),7.2,align='right')
  for i,v in enumerate(xt):
   xp=self.X(v);ln(xp,y+h,xp,y+h+3,GRAY);txt(xp,y+h+12,xl[i] if xl else f'{v:g}',7.1,align='center')
  ln(x,y,x,y+h,GRAY);ln(x,y+h,x+w,y+h,GRAY)
  if xlab:txt(x+w/2,y+h+25,xlab,8,align='center')
  if ylab:
   c.saveState();c.translate(x-29,H-(y+h/2));c.rotate(90);c.setFont('Reg',9.1);c.setFillColor(HexColor(INK));c.drawCentredString(0,0,ylab);c.restoreState()
 def X(self,v):return self.x+self.w*(v-self.xlim[0])/(self.xlim[1]-self.xlim[0])
 def Y(self,v):return self.y+self.h*(self.ylim[1]-v)/(self.ylim[1]-self.ylim[0])
 def series(self,x,y,col,sh,joined=True,r=2.05,width=1.05):
  pts=[(self.X(a),self.Y(b)) for a,b in zip(x,y) if np.isfinite(a) and np.isfinite(b)]
  if joined:
   for (a,b),(u,v) in zip(pts,pts[1:]):ln(a,b,u,v,col,width)
  for a,b in pts:mark(a,b,col,sh,r)
 def diag(self,lo,hi):
  ln(self.X(lo),self.Y(lo),self.X(hi),self.Y(hi),GRAY,.75,[3,2])
def save():c.showPage();c.save()
def get(file):return pd.read_csv(D/file)
s=get('target_scores.csv.gz'); v1=get('simulation_II_v1_reference_target_scores.csv.gz')
keys=['panel','arm','target','method']
assert len(v1)==84 and not s.duplicated(keys).any() and not v1.duplicated(keys).any()
rep=s.set_index(keys).index.isin(v1.set_index(keys).index);assert rep.sum()==len(v1)
ref=pd.concat([s[~rep],v1],ignore_index=True)
# Both habitat panels follow the simulation report, including its fixed singleton penalty.
habitat_report = s.loc[s.simulation.eq('II')]
obs=get('omitsource_fits.csv'); btl=get('results_31_bottles.csv'); sweep=get('lake_penalty_sweep.csv')
def figure1():
 from overview_figure import render
 render()

def small_source_density():
 from sourceid_figures import small_source_density as render_density
 render_density()

if __name__=='__main__':
 from results_plates import render
 figure1()
 render()
 small_source_density()
