"""One mechanism diagram: axial view of precession and two phase clocks.

Exact example delta=1/sqrt(15), input |+Z>, snapshot beta=pi/8.
The left circle is the magnified transverse Bloch projection, not a real-space
trajectory and not an equatorial orbit. Its axial component is constant.
"""

import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/quantumsss_precession_schematic_mpl")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Circle
import numpy as np

from plot_parallel_transport_frame import configure_style


OUT=Path(__file__).resolve().parents[2]/"dynamic"/"figures"
BLUE,ORANGE,GREEN,GRAY,INK="#2374BC","#D26341","#008F81","#B8C8D3","#19334A"


def arrow(ax,start,end,color,lw=2.3,scale=18):
    ax.add_patch(FancyArrowPatch(start,end,arrowstyle="-|>",mutation_scale=scale,
                                 linewidth=lw,color=color,shrinkA=0,shrinkB=0))


def angular_arc(ax,radius,start,end,color,lw=2):
    a=np.linspace(start,end,100)
    x,y=radius*np.cos(a),radius*np.sin(a)
    ax.plot(x,y,color=color,lw=lw)
    arrow(ax,(x[-8],y[-8]),(x[-1],y[-1]),color,lw,13)


def clock(ax,angle,color):
    ax.add_patch(Circle((0,0),1,fill=False,ec=GRAY,lw=1.2))
    ax.plot([-1.12,1.14],[0,0],color=GRAY,lw=.9)
    ax.plot([0,0],[-1.12,1.12],color=GRAY,lw=.9)
    ax.scatter(1,0,s=22,color=GRAY,zorder=3)
    ax.text(1.10,-.20,"1",color=GRAY,fontsize=10)
    ax.text(-.12,1.13,"i",color=GRAY,fontsize=10)
    arrow(ax,(0,0),(np.cos(angle),np.sin(angle)),color,2.8,19)
    angular_arc(ax,.52,0,angle,color)
    ax.set(xlim=(-1.3,1.35),ylim=(-1.3,1.35))
    ax.set_aspect("equal");ax.axis("off")


def main():
    configure_style()
    delta=1/np.sqrt(15);theta=np.arctan(delta)
    beta=np.pi/8;phi=4*beta
    sine,cosine=np.sin(theta),np.cos(theta)
    axis=np.array([sine,0,cosine])
    e1=np.array([-cosine,0,sine]);e2=np.array([0,-1,0])
    m=cosine*axis+sine*(np.cos(phi)*e1+np.sin(phi)*e2)
    # Verify the geometric picture against the SU(2) propagator at the snapshot.
    X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]],complex)
    Z=np.diag([1,-1]);N=(Z+delta*X)/np.sqrt(1+delta**2)
    M=np.cos(phi/2)*np.eye(2)-1j*np.sin(phi/2)*N
    psi=M[:,0]
    measured=np.array([np.vdot(psi,p@psi).real for p in (X,Y,Z)])
    np.testing.assert_allclose(m,measured,atol=1e-14)
    np.testing.assert_allclose([np.dot(m,e1),np.dot(m,e2)],
                               sine*np.array([np.cos(phi),np.sin(phi)]),atol=1e-14)

    fig=plt.figure(figsize=(13.5,8.3),facecolor="white")
    fig.text(.045,.95,"常 δ：圆周进动与相位积累，同一时刻看清楚",fontsize=22,weight="bold")
    fig.text(.045,.885,r"具体例子：$\delta=1/\sqrt{15}$，初态 $|+Z\rangle$；画在 $\beta=\pi/8$，此时 $\Phi=4\beta=\pi/2$",
             fontsize=13,color=INK)
    fig.text(.07,.815,"① 沿固定进动轴俯视：转过四分之一圈",fontsize=14,weight="bold")
    a=fig.add_axes([.035,.24,.47,.54])
    a.set_aspect("equal");a.axis("off")
    a.set(xlim=(-1.6,1.8),ylim=(-1.4,1.65))
    az=np.linspace(0,2*np.pi,500)
    a.plot(np.cos(az),np.sin(az),color=GRAY,lw=1.8,ls="--")
    active=np.linspace(0,phi,150)
    a.plot(np.cos(active),np.sin(active),color=BLUE,lw=4)
    arrow(a,(np.cos(phi-.17),np.sin(phi-.17)),(0,1),BLUE,3,18)
    arrow(a,(0,0),(1,0),GRAY,2,15)
    arrow(a,(0,0),(0,1),BLUE,2.8,20)
    a.scatter(1,0,s=65,color=INK,zorder=5)
    a.scatter(0,1,s=85,color=BLUE,zorder=5)
    a.add_patch(Circle((0,0),.065,facecolor="white",edgecolor=ORANGE,lw=1.6,zorder=8))
    a.scatter(0,0,s=10,color=ORANGE,zorder=9)
    a.text(.12,-.21,r"$\boldsymbol{n}_0$ 朝向读者",color=ORANGE,fontsize=12)
    a.text(1.08,-.12,"起点\n"+r"$\Phi=0$",fontsize=12)
    a.text(-.32,1.15,"当前态方向\n"+r"$\Phi=\pi/2$",fontsize=12,color=BLUE,ha="center")
    angular_arc(a,.49,0,phi,GREEN,2.2)
    a.text(.39,.38,r"$\Phi=\pi/2$",fontsize=18,color=GREEN)
    fig.text(.065,.265,"灰色虚线：余下轨道；蓝色：已经走过",fontsize=10,color="#586D7C")
    fig.text(.065,.227,r"圆的实际半径为 $1/4$；此处放大显示",fontsize=11)
    fig.text(.065,.185,r"固定轴：$\boldsymbol{n}_0=(1,0,\sqrt{15})/4$",fontsize=12)
    fig.text(.065,.153,r"轴向分量不变：$\boldsymbol{n}_0\!\cdot\!\boldsymbol{m}_\chi=\sqrt{15}/4$",fontsize=11)

    fig.text(.56,.815,"② 同一时刻，两条分支积累相反相位",fontsize=14,weight="bold")
    plus=fig.add_axes([.55,.49,.18,.29]);minus=fig.add_axes([.78,.49,.18,.29])
    clock(plus,-phi/2,BLUE);clock(minus,phi/2,ORANGE)
    fig.text(.64,.777,r"$|+\boldsymbol{n}_0\rangle$",fontsize=17,ha="center",color=BLUE)
    fig.text(.87,.777,r"$|-\boldsymbol{n}_0\rangle$",fontsize=17,ha="center",color=ORANGE)
    fig.text(.64,.46,r"$e^{-i\Phi/2}=e^{-i\pi/4}$",fontsize=17,ha="center",color=BLUE)
    fig.text(.87,.46,r"$e^{+i\Phi/2}=e^{+i\pi/4}$",fontsize=17,ha="center",color=ORANGE)
    fig.text(.64,.405,"顺时针 45°",fontsize=11,ha="center")
    fig.text(.87,.405,"逆时针 45°",fontsize=11,ha="center")
    fig.text(.755,.325,r"相位差：$\ (+\pi/4)-(-\pi/4)=\pi/2=\Phi$",fontsize=17,ha="center",color=GREEN)
    fig.text(.755,.255,r"$\chi(t)=a_+e^{-i\Phi/2}|+\boldsymbol{n}_0\rangle$",fontsize=15,ha="center")
    fig.text(.78,.212,r"$+a_-e^{+i\Phi/2}|-\boldsymbol{n}_0\rangle$",fontsize=15,ha="center")
    fig.text(.755,.165,r"$|a_+|^2$、$|a_-|^2$ 不变；相位钟只画单位相位因子",fontsize=10,ha="center",color="#586D7C")
    fig.add_artist(plt.Line2D([.045,.955],[.13,.13],transform=fig.transFigure,color=GRAY,lw=1))
    fig.text(.045,.082,r"走完一圈：$\Phi=2\pi$，两支相位均变为 $-1$，$\chi(T_2)=-\chi(0)$；完整第二段为 $D_2(T_2)=-F_f$。",
             fontsize=12)
    fig.text(.045,.032,"左图是活动标架中的 Bloch 向量横向投影；圆心为轨道中心，不代表完整 Bloch 向量为零。",fontsize=10,color="#586D7C")
    OUT.mkdir(parents=True,exist_ok=True)
    for suffix in ("png","pdf","svg"):
        file=OUT/f"precession_phase_schematic.{suffix}"
        fig.savefig(file,dpi=190,facecolor="white")
        print(file)
    plt.close(fig)


if __name__=="__main__":main()
