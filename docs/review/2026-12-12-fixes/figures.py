"""Rebuild the scientific figures from before.toml and after.toml (Python 3.11+, matplotlib, numpy)."""
from pathlib import Path
import tomllib
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import NullLocator
from matplotlib import font_manager
root=Path(__file__).resolve().parent
out=root/"assets"
out.mkdir(exist_ok=True)
before=tomllib.loads((root/"before.toml").read_text(encoding="utf8"))
after=tomllib.loads((root/"after.toml").read_text(encoding="utf8"))
ink="#153550"
green="#00746f"
red="#bd402f"
axis="#50677a"
fonts={f.name for f in font_manager.fontManager.ttflist}
family=next((f for f in ("Yu Gothic","Noto Sans CJK JP","Meiryo","Hiragino Sans") if f in fonts),"sans-serif")
plt.rcParams.update({"font.family":family,"font.size":17,"font.weight":"medium","axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#a3b3bf","axes.labelcolor":ink,"axes.labelpad":7,"text.color":ink,"xtick.color":axis,"ytick.color":axis,"axes.unicode_minus":False,"xtick.labelsize":15,"ytick.labelsize":15,"svg.fonttype":"none","svg.hashsalt":"HDDP","lines.linewidth":3.1,"mathtext.fontset":"stixsans"})
def chart():
    f,a=plt.subplots(figsize=(7.4,4.95),layout="constrained")
    a.grid(True,axis="y",lw=0.8,color="#dce4eb",zorder=-1)
    a.set_axisbelow(True)
    return f,a
def save(name):
    with mpl.rc_context({"svg.fonttype":"path"}):
        f.savefig(out/(name+".svg"),metadata={"Date":None})
    plt.close(f)
def legend(**kwargs):
    a.legend(frameon=False,fontsize=15,handlelength=1.45,**kwargs)
def stages():
    a.set_xticks([1,10,20,30,39])
    a.set(xlim=(0,40),xlabel="区間 k")

f,a=chart()
k=np.arange(1,40)
a.plot(k,np.abs(before["bound"]["u"]),ls="--",marker="o",ms=4,color=red,label="修正前")
a.plot(k,np.abs(after["bound"]["u"]),color=green,marker=".",ms=6,label="修正後")
a.axhline(.8,ls=":",color=ink,lw=1.9)
a.text(20,.845,"上限 0.8",color=ink,ha="center",fontsize=15)
a.set(ylim=(0,1.09),ylabel=r"入力の絶対値 $|u_k|$")
stages()
legend(loc="upper center",bbox_to_anchor=(.5,1.05),ncol=2)
save("limit")
f,a=chart()
x=np.arange(40)
delta=np.array(after["lqr"]["state"])[::2]+10
a.plot(x,delta,color=green,label="修正後の保存値")
a.plot(x,np.zeros(40),color=red,ls="--",label="修正前の保存値")
a.set(xlabel="初期点からの区間数",ylabel="第1状態の変化量",ylim=(-.7,11.3),xlim=(-.3,40))
a.set_xticks([0,10,20,30,39])
a.text(38.7,10.4,f"{delta[-1]:.2f}",color=green,ha="right")
legend(loc="upper left")
save("step")
f,a=chart()
x=np.linspace(-1,1,401)
a.plot(x,-x**2/2,color=ink)
a.scatter([-1,1],[-.5,-.5],s=118,color=green,zorder=3)
a.scatter([0],[0],color=red,s=118,zorder=3)
a.text(0,.04,r"修正前  $\alpha=0$",ha="center",color=red)
a.text(0,-.51,r"修正後  $|\alpha|=1$",ha="center",color=green)
a.set(xlim=(-1.12,1.12),ylim=(-.6,.13),xlabel=r"ステップ $s$",ylabel=r"目的関数 $q(s)$")
save("hard")
f,a=chart()
a.plot([0,1,2],[10,1110,2210],ls="--",marker="o",color=red,label="修正前")
a.plot([0,1,2],[10,10,10],marker="o",color=green,label="修正後")
a.set_xticks([0,1,2],["実行前","1回目の後","2回目の後"])
a.set(ylim=(-160,2500),ylabel="元の配列の要素数",xlim=(-.12,2.12))
a.text(1,1240,"1,110",color=red,ha="center")
a.text(1.95,2310,"2,210",color=red,ha="right")
a.text(1.95,124,"10",color=green,ha="right")
legend(loc="upper left")
save("initial")
f,a=chart()
x=np.linspace(-1,1,401)
a.plot(x,x,color=ink)
a.scatter([-1],[-1],color=green,s=115,zorder=3)
a.text(-.89,-1.03,r"修正後  $s=-1$",color=green)
a.set(xlim=(-1.12,1.12),ylim=(-1.25,1.25),xlabel=r"ステップ $s$",ylabel=r"目的関数 $q(s)$")
save("flat")
f,a=chart()
x=np.linspace(-3,3,600)
a.grid(False)
a.fill_between(x,-3,np.minimum(3,1-x),color="#fde2db")
a.plot(x,1-x,ls="--",color=red,lw=2)
a.fill([-1,1,1,-1],[-1,-1,1,1],color=green,alpha=.21)
a.plot([-1,1,1,-1,-1],[-1,-1,1,1,-1],color=green,ls="--",lw=2)
a.axhline(0,color=axis,lw=.7)
a.axvline(0,color=axis,lw=.7)
a.scatter([-2,2], [0,-2], color=red,s=100,zorder=4)
a.text(-2.8,.24,"負の残差",color=red,fontsize=14)
a.text(1.9,-2.63,"相殺",color=red,ha="center",fontsize=14)
a.text(.05,2.07,"和の境界",color=red,fontsize=14)
a.text(0,-.68,"最大絶対値",ha="center",color=green,fontsize=13)
a.set(xlim=(-3,3),ylim=(-3,3),xlabel=r"$\psi_1/\tau$",ylabel=r"$\psi_2/\tau$",aspect="equal")
a.set_xticks(range(-3,4));a.set_yticks(range(-3,4))
save("region")
f,a=chart()
deg=np.linspace(0,180,501)
a.plot(deg,np.sin(np.deg2rad(deg)),color=ink)
a.scatter([0,180],[0,0],color=red,s=108,zorder=4)
a.text(90,.10,"両端で分母が 0",ha="center",color=red)
a.set(xlim=(-7,187),ylim=(-.07,1.12),xlabel="軌道傾斜角 i（度）",ylabel=r"$\|\mathbf{k}\times\mathbf{h}\|/\|\mathbf{h}\|$")
a.set_xticks([0,45,90,135,180])
save("inclination")
