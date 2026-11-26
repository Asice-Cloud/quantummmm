"""Local precession-axis tilt and state displacement on a frozen one-turn pulse."""
import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp
from scipy.optimize import brentq
from scipy.spatial.transform import Rotation

from analyze_fixed_E_ratio import S, axes
from plot_calibrated_bloch_spheres import AXES, N0, INK, MUTED
from scan_calibrated_ratio_dynamics import DELTA, configure_style, save
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D


def pulled_back_state(p, s):
    # Apply the inverse nominal Bloch rotation to the actual state at the same s.
    def rhs(angle, m):
        field = np.array([0., np.sin(angle), p*np.cos(angle)])/DELTA
        return np.cross(field, m)

    solution = solve_ivp(rhs, (0, np.pi/2), N0, t_eval=s, method="DOP853",
                         rtol=2e-13, atol=2e-15, max_step=.04)
    if not solution.success:
        raise RuntimeError(solution.message)
    m = Rotation.from_rotvec(s[:,None]*AXES[0]).apply(solution.y.T)
    m = Rotation.from_rotvec(-4*s[:,None]*N0).apply(m)
    np.testing.assert_allclose(np.linalg.norm(m, axis=1), 1, atol=1e-11, rtol=0)
    # Log map at N0, with horizontal direction Y cross N0 and vertical +Y.
    transverse = np.column_stack((m @ np.cross(AXES[1], N0), m[:,1]))
    length = np.linalg.norm(transverse, axis=1)
    angle = np.rad2deg(np.arctan2(length, m @ N0))
    return transverse*np.divide(angle, length, out=np.zeros_like(angle), where=length>0)[:,None]


def main():
    configure_style()
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.6, 5.2), gridspec_kw={"width_ratios":[1.15,1]})
    fig.subplots_adjust(left=.09,right=.97,top=.735,bottom=.19,wspace=.27)
    fig.text(.08,.93,"同一条脉冲上，轴经过原方向时，态在哪里？",color=INK,weight="bold",fontsize=18)
    fig.text(.08,.859,r"第二段入口统一取 $|+N_0\rangle$　·　锁定 $r_0=1$ 的一圈脉冲　·　只改变弱隧穿峰值",color=MUTED,fontsize=11)
    theta0 = np.arctan(DELTA)
    colors = ["#22699a","#c05a2c"]
    np.testing.assert_allclose(pulled_back_state(1., S),0,atol=1e-9)
    # The perturbing Z is rotated into the input frame of the nominal motion.
    transported_z = Rotation.from_rotvec(S[:,None]*AXES[0]).apply(AXES[2])
    transported_z = Rotation.from_rotvec(-4*S[:,None]*N0).apply(transported_z)
    a = cumulative_simpson(transported_z*np.cos(S[:,None])/(2*DELTA), x=S, axis=0, initial=0.)
    np.testing.assert_allclose(a[-1], 15*np.pi/32*N0+np.sqrt(15)/8*AXES[1], atol=1e-10)
    tangent = 2*np.cross(a,N0)
    slope_xy = np.rad2deg(np.column_stack((tangent @ np.cross(AXES[1], N0), tangent[:,1])))
    slope_angle = np.rad2deg(DELTA/(1+DELTA**2)*(1-3*np.cos(S)**2))
    at = np.arange(120, len(S), 160)
    for p, color in zip((.99,1.01),colors):
        cross = brentq(lambda s: axes(s,p)[1]-theta0,0,np.pi/2)
        s = np.unique(np.r_[S,cross])
        xc = np.searchsorted(s,cross)
        tilt = np.rad2deg(axes(s,p)[1]-theta0)
        xy = pulled_back_state(p,s)
        for ax, a, b in ((left,np.rad2deg(s),tilt),(right,xy[:,0],xy[:,1])):
            ax.plot(a,b,color=color,lw=2)
            ax.plot(a[xc],b[xc],"D",ms=5.5,mfc="white",mec=color,mew=1.4)
            ax.plot(a[-1],b[-1],"s",ms=5,color=color,clip_on=False)
        left.plot(np.rad2deg(S[at]), (p-1)*slope_angle[at], "o", ms=4, mfc="white", mec=color)
        right.plot(*((p-1)*slope_xy[at]).T, "o", ms=4, mfc="white", mec=color)
        print(p, "crossing progress (degrees)", np.rad2deg(cross), "state distances at crossing and end", np.linalg.norm(xy[[xc,-1]],axis=1))
        np.testing.assert_allclose(xy[-1], [np.rad2deg((p-1)*np.sqrt(15)/4),0],atol=.013)
    left.axhline(0,color=INK,ls=":",lw=1.2,zorder=0)
    right.plot(0,0,'o',ms=6,mfc=INK,mec="white",mew=.8)
    left.set(xlim=(0,90),xticks=[0,15,30,45,60,75,90],xlabel=r"校准角进度 $s=\beta_{r_0}(t)$（°）",
             ylabel=r"瞬时轴偏角 $\vartheta_p-\vartheta_0$（°）",title="进动轴怎样偏离")
    right.set(aspect='equal',xlabel=r"沿 $Y\times N_0$ 的角位移（°）",
              ylabel=r"沿 $Y$ 的角位移（°）",title="扣除校准演化后的态轨迹")
    for ax in (left,right):
        ax.spines[["right","top"]].set_visible(False)
        ax.grid(lw=.55,color="#dce4e8")
        ax.tick_params(labelsize=9,length=2.5)
    handles = [Line2D([],[],color=c,label=fr"$r={p}$",lw=2) for c,p in zip(colors,(.99,1.01))]
    handles += [Line2D([],[],ls="none",marker=m,mec=INK,mfc=fc,label=label,ms=5.5)
                for m,fc,label in (("o","white","一阶解析预测"),("D","white","轴经过校准方向"),("s",INK,"段末"))]
    fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(.52,.004),ncol=5,frameon=False,fontsize=10)
    save(fig,"ratio_axis_and_state")


if __name__ == "__main__":
    main()
