"""Reproduce scientific demonstration media from bundled synthetic model inputs."""
from pathlib import Path
import sys, tempfile, subprocess, math
from PIL import Image, ImageDraw, ImageFont
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
OUT=ROOT/"docs"
def font(n,bold=False):
    for p in (Path("C:/Windows/Fonts/"+("segoeuib.ttf" if bold else "segoeui.ttf")),Path("/usr/share/fonts/truetype/dejavu/"+("DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"))):
        if p.exists():return ImageFont.truetype(str(p),n)
    return ImageFont.load_default()
def canvas(title,subtitle,footer):
    im=Image.new("RGB",(1440,900),"#101c25");d=ImageDraw.Draw(im)
    def text(x,y,s,n=23,c="#dce9ed",bold=False):
        d.text((x,y),str(s),font=font(n,bold),fill=c)
    d.rectangle((0,0,1440,8),fill="#60d1b6")
    text(40,30,"BEGOVIC / NUMERICAL EXPERIMENT",19,"#80a9b2",True)
    text(40,70,title,43,bold=True)
    text(42,135,subtitle,22,"#a7bcc6")
    text(42,852,footer,18,"#a7bcc6")
    return im,d,text
def axes(d,text,rect,xlim,ylim,xlabel,ylabel):
    l,t,r,b=rect
    d.rounded_rectangle((l-72,t-56,r+25,b+66),12,fill="#192d38",outline="#3c5662")
    text(l-56,t-42,ylabel,20,"#aac5cb",True)
    def xy(x,y):
        return (l+(r-l)*(x-xlim[0])/(xlim[1]-xlim[0]), b-(b-t)*(y-ylim[0])/(ylim[1]-ylim[0]))
    for i in range(5):
        v=ylim[0]+(ylim[1]-ylim[0])*i/4
        _,y=xy(xlim[0],v);d.line((l,y,r,y),fill="#304854",width=1)
        text(l-65,y-11,f"{v:.3g}",17,"#aac5cb")
        v=xlim[0]+(xlim[1]-xlim[0])*i/4
        x,_=xy(v,ylim[0]);text(x-12,b+8,f"{v:.3g}",17,"#aac5cb")
    text((l+r)//2-65,b+36,xlabel,17,"#aac5cb")
    return xy
def line(d,xy,points,color,width=4):
    points=[xy(x,y) for x,y in points]
    if len(points)>1:d.line(points,fill=color,width=width)
def card(d,text,x,y,label,value,width=306):
    d.rounded_rectangle((x,y,x+width,y+92),10,fill="#1a303b",outline="#3c5662")
    text(x+16,y+12,label,18,"#aac5cb")
    text(x+16,y+43,value,27,"#eaf5f4",True)
def media(images,stem):
    OUT.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as td:
        td=Path(td);count=0
        for im in images:
            for _ in range(12):
                im.save(td/f"{count:04d}.png");count+=1
        images[-1].save(OUT/(stem+".png"))
        cmd=["ffmpeg","-hide_banner","-loglevel","error","-y","-framerate","8","-i",str(td/"%04d.png")]
        subprocess.run(cmd+["-vf","scale=1200:-2","-c:v","libx264","-crf","20","-pix_fmt","yuv420p","-movflags","+faststart",str(OUT/(stem+".mp4"))],check=True)
        subprocess.run(cmd+["-filter_complex","scale=1000:-2,split[a][b];[a]palettegen=max_colors=128[p];[b][p]paletteuse=dither=bayer","-loop","0",str(OUT/(stem+".gif"))],check=True)
        print("Generated",count,"frames from computed model results.")

def main():
    from genesis import load_cohorts,analyze,landmark_contrast
    report=analyze(load_cohorts(ROOT/"examples/synthetic.csv"),4,[1,2,3,4])
    a,b=report["groups"]["A"],report["groups"]["B"]
    rows=landmark_contrast(a,b,[1,2,3,4])
    images=[]
    colors=["#62d3b7","#f4b876"]
    for row in rows:
        t=row["time"]
        im,d,tx=canvas("Survival landmark comparison","Right-continuous Kaplan-Meier curves / fabricated cohorts","Descriptive contrast only; no clinical data, causal claim or contrast confidence interval.")
        xy=axes(d,tx,(114,266,1025,626),(0,5),(0,1),"Observed time","Survival probability")
        for cohort,color in zip((a,b),colors):
            pts=[(0,1)];prev=1
            for e in cohort["timeline"]:
                pts.extend([(e["time"],prev),(e["time"],e["survival"])]);prev=e["survival"]
            line(d,xy,pts,color)
            for e in cohort["timeline"]:
                if e["censored"]:
                    x,y=xy(e["time"],e["survival"]);d.line((x-5,y-5,x+5,y+5),fill=color,width=3);d.line((x-5,y+5,x+5,y-5),fill=color,width=3)
        x,_=xy(t,0);d.line((x,266,x,626),fill="#e0e9ed",width=2)
        for key,color in zip(("reference","comparison"),colors):
            x,y=xy(t,row[key]["survival"]);d.ellipse((x-7,y-7,x+7,y+7),fill=color,outline="#101c25",width=2)
        tx(110,176,"A / reference",22,colors[0],True);tx(345,176,"B / comparison",22,colors[1],True);tx(650,176,"x = censor",19,"#a7bcc6")
        card(d,tx,1090,210,"Landmark time",f"{t:g}",310)
        card(d,tx,1090,319,"Survival A",f"{row['reference']['survival']:.1%}",310)
        card(d,tx,1090,428,"Survival B",f"{row['comparison']['survival']:.1%}",310)
        card(d,tx,1090,537,"B minus A",f"{100*row['difference']:+.1f} pp",310)
        tx(110,748,"Risk counts just before landmark",22,bold=True)
        tx(110,785,f"A: {row['reference']['at_risk_before']}   |   B: {row['comparison']['at_risk_before']}",27)
        images.append(im)
    media(images,"landmark-contrast")
if __name__=="__main__":main()
